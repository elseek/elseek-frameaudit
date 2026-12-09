# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Outputs: tables, per-residue tracks, figures, HTML report, methods text.

A run writes a directory usable as supplementary material without further
processing: tab-separated tables for the epitope and antigen rankings, a
per-residue track per antigen for re-plotting, candidate peptides as FASTA,
one figure per antigen, and a methods paragraph recording the parameters and
software versions used.
"""

from __future__ import annotations

import csv
import html
import platform
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

from . import __author__, __version__
from . import patch as patch_mod
from . import structure as structure_mod
from .pipeline import AntigenRun, RunConfig

EPITOPE_COLUMNS = [
    "rank", "virus", "virus_name", "gene", "antigen", "role", "reference",
    "start", "end", "length", "peptide", "composite", "zone", "source",
    "conservation", "identity", "combined_z", "methods_supporting",
    "c_conservation", "c_antigenicity", "c_accessibility", "c_tcell",
    "hydropathy", "hydropathy_penalty",
    "rsa", "protrusion", "accessibility_source",
    "glycan_shielding", "n_sequons", "n_sequons_annotated", "glycan_penalty",
    "drift", "drift_penalty",
    "parker", "emini", "flexibility", "kolaskar_tongaonkar", "chou_fasman_turn",
    "mhc_i_alleles", "mhc_ii_alleles", "mhc_i_coverage", "mhc_ii_coverage",
    "liability_worst", "liability_high", "liability_medium", "liability_low",
    "liability_motifs", "free_cysteines", "gravy", "isoelectric_point",
    "net_charge_pH74", "molecular_weight",
    "human_identical_run", "human_shuffled_mean", "human_shuffled_p",
    "human_protein", "human_local_identity",
    "panel_identical_run", "panel_local_identity", "panel_nearest",
]

PATCH_COLUMNS = [
    "rank", "virus", "virus_name", "gene", "antigen", "reference", "pdb",
    "seed", "segments", "n_residues", "n_segments", "area_A2", "score",
    "conservation", "accessibility", "mean_rsa", "protrusion", "shielding",
    "drift", "n_sequons", "residues",
]

ANTIGEN_COLUMNS = [
    "rank", "virus", "virus_name", "gene", "antigen", "role", "reference",
    "length", "homologues", "mean_conservation", "accessible_fraction",
    "n_epitopes", "best_composite", "mean_top3_composite", "antigen_score",
    "alignment_method", "topology", "structure_tier", "structure",
    "tcell_available", "notes",
]


def _fmt(value, digits: int = 4) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return str(value)


def write_epitope_table(runs: Sequence[AntigenRun], path: Path) -> int:
    rows = []
    allep = [(r, e) for r in runs for e in r.epitopes]
    allep.sort(key=lambda pair: -pair[1].composite)
    for rank, (_run, e) in enumerate(allep, start=1):
        extra: Dict[str, object] = {}
        dev = _dev_for(_run, e)
        if dev is not None:
            extra.update({
                "liability_worst": dev.worst_severity,
                "liability_high": dev.n_high,
                "liability_medium": dev.n_medium,
                "liability_low": dev.n_low,
                "liability_motifs": " ".join(str(x) for x in dev.liabilities),
                "free_cysteines": " ".join(
                    str(c.position) for c in dev.unpaired_in_peptide),
                "gravy": _fmt(dev.gravy, 3),
                "isoelectric_point": _fmt(dev.isoelectric_point, 2),
                "net_charge_pH74": _fmt(dev.net_charge, 2),
                "molecular_weight": _fmt(dev.molecular_weight, 1),
            })
        sim = _sim_for(_run, e)
        if sim is not None:
            # The panel comparison and the human screen are independent: a run
            # may carry one without the other, and an unscreened field is left
            # blank rather than written as a zero that would read as a measured
            # absence of mimicry.
            if _run.selfsim.human_screened:
                extra.update({
                    "human_identical_run": sim.self_length,
                    "human_shuffled_mean": _fmt(sim.shuffled_mean, 2),
                    "human_shuffled_p": _fmt(sim.shuffled_p, 3),
                    "human_protein": "; ".join(sim.self_proteins[:3]),
                    "human_local_identity": _fmt(sim.self_identity, 3),
                })
            if sim.cross_antigen or sim.cross_length:
                extra.update({
                    "panel_identical_run": sim.cross_length,
                    "panel_local_identity": _fmt(sim.cross_identity, 3),
                    "panel_nearest": sim.cross_antigen,
                })
        rows.append({
            **extra,
            "rank": rank, "virus": e.virus, "virus_name": e.virus_name,
            "gene": e.gene, "antigen": e.antigen_name, "role": e.role,
            "reference": e.reference, "start": e.start, "end": e.end,
            "length": e.length, "peptide": e.peptide,
            "composite": _fmt(e.composite), "zone": e.zone, "source": e.source,
            "conservation": _fmt(e.conservation), "identity": _fmt(e.identity),
            "combined_z": _fmt(e.combined_z), "methods_supporting": e.n_methods_supporting,
            "c_conservation": _fmt(e.components.get("conservation")),
            "c_antigenicity": _fmt(e.components.get("antigenicity")),
            "c_accessibility": _fmt(e.components.get("accessibility")),
            "c_tcell": _fmt(e.components.get("tcell")),
            "hydropathy": _fmt(e.hydropathy, 3),
            "hydropathy_penalty": _fmt(e.hydropathy_penalty, 3),
            # Measured exposure, shielding and drift are written out even
            # though only exposure enters the score, because a column the
            # report prints in prose and the table omits cannot be checked.
            # An unmodelled residue leaves rsa and protrusion blank rather
            # than zero, which would read as "measured, and buried".
            "rsa": _fmt(e.rsa, 3),
            "protrusion": _fmt(e.protrusion, 3),
            "accessibility_source": e.accessibility_source,
            "glycan_shielding": _fmt(e.glycan_shielding, 3),
            "n_sequons": e.n_sequons,
            "n_sequons_annotated": e.n_sequons_annotated,
            "glycan_penalty": _fmt(e.glycan_penalty, 3),
            "drift": _fmt(e.drift, 4),
            "drift_penalty": _fmt(e.drift_penalty, 3),
            "parker": _fmt(e.method_scores.get("parker"), 3),
            "emini": _fmt(e.method_scores.get("emini"), 3),
            "flexibility": _fmt(e.method_scores.get("flexibility"), 4),
            "kolaskar_tongaonkar": _fmt(e.method_scores.get("kolaskar_tongaonkar"), 4),
            "chou_fasman_turn": _fmt(e.method_scores.get("chou_fasman_turn"), 4),
            "mhc_i_alleles": _fmt(e.tcell.get("mhc_i_alleles"), 0),
            "mhc_ii_alleles": _fmt(e.tcell.get("mhc_ii_alleles"), 0),
            "mhc_i_coverage": _fmt(e.tcell.get("mhc_i_coverage"), 3),
            "mhc_ii_coverage": _fmt(e.tcell.get("mhc_ii_coverage"), 3),
        })
    _write_tsv(path, EPITOPE_COLUMNS, rows)
    return len(rows)


def _dev_for(run: AntigenRun, epitope):
    """The developability profile of one epitope, matched on its span."""
    if run is None or run.developability is None:
        return None
    for prof in run.developability.profiles:
        if prof.start == epitope.start and prof.end == epitope.end:
            return prof
    return None


def _sim_for(run: AntigenRun, epitope):
    if run is None or run.selfsim is None:
        return None
    for rep in run.selfsim.reports:
        if rep.start == epitope.start and rep.end == epitope.end:
            return rep
    return None


def write_patch_table(runs: Sequence[AntigenRun], path: Path) -> int:
    """Conformational patches, ranked within each antigen.

    Ranked per antigen rather than pooled, because a patch score is a property
    of one surface and the number of patches an antigen yields depends on how
    much of it was solved; pooling would let a well-resolved structure crowd
    out a sparsely modelled one.
    """
    rows = []
    for run in runs:
        if not run.patches:
            continue
        s = run.summary
        for rank, patch in enumerate(run.patches, start=1):
            rows.append({
                "rank": rank, "virus": s.virus, "virus_name": s.virus_name,
                "gene": s.gene, "antigen": s.antigen_name,
                "reference": s.reference,
                "pdb": run.patches.pdb_id.upper(), "seed": patch.seed,
                "segments": patch.label,
                "n_residues": len(patch.residues),
                "n_segments": patch.n_segments,
                "area_A2": f"{patch.area:.0f}",
                "score": _fmt(patch.composite),
                "conservation": _fmt(patch.conservation),
                "accessibility": _fmt(patch.accessibility),
                "mean_rsa": _fmt(patch.rsa, 3),
                "protrusion": _fmt(patch.protrusion, 3),
                "shielding": _fmt(patch.shielding, 3),
                "drift": _fmt(patch.drift, 4),
                "n_sequons": patch.n_sequons,
                "residues": " ".join(str(r) for r in patch.residues),
            })
    _write_tsv(path, PATCH_COLUMNS, rows)
    return len(rows)


def write_antigen_table(runs: Sequence[AntigenRun], path: Path) -> int:
    summaries = sorted((r.summary for r in runs), key=lambda s: -s.antigen_score)
    rows = []
    for rank, s in enumerate(summaries, start=1):
        rows.append({
            "rank": rank, "virus": s.virus, "virus_name": s.virus_name,
            "gene": s.gene, "antigen": s.antigen_name, "role": s.role,
            "reference": s.reference, "length": s.length, "homologues": s.n_homologues,
            "mean_conservation": _fmt(s.mean_conservation),
            "accessible_fraction": _fmt(s.accessible_fraction, 3),
            "n_epitopes": s.n_epitopes,
            "best_composite": _fmt(s.best_composite),
            "mean_top3_composite": _fmt(s.mean_top3_composite),
            "antigen_score": _fmt(s.antigen_score),
            "alignment_method": s.alignment_method, "topology": s.topology,
            # Which structural tier stood behind the exposure values, as one
            # word, and then the entry itself. A predicted model is labelled
            # as one here and not only in the HTML, so a reader who works
            # from the tables cannot mistake it for an experiment.
            "structure_tier": s.structure_tier, "structure": s.structure,
            "tcell_available": "yes" if s.tcell_available else "no",
            "notes": s.notes,
        })
    _write_tsv(path, ANTIGEN_COLUMNS, rows)
    return len(rows)


def _write_tsv(path: Path, columns: Sequence[str], rows: Sequence[Dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_tracks(run: AntigenRun, path: Path) -> None:
    """Per-residue values for one antigen, one row per reference position."""
    cons = run.conservation
    prof = run.profiles
    tcell_track = run.tcell.combined_promiscuity() if run.tcell else None
    epi_mask = np.zeros(len(cons.reference_seq), dtype=int)
    for e in run.epitopes:
        epi_mask[e.start - 1 : e.end] = 1

    columns = ["position", "residue", "zone", "conservation", "entropy", "identity",
               "gap_frac", "consensus", "combined_z", "parker", "emini",
               "flexibility", "kolaskar_tongaonkar", "chou_fasman_turn",
               "kyte_doolittle", "tcell_promiscuity", "in_epitope"]
    rows = []
    for i, residue in enumerate(cons.reference_seq):
        rows.append({
            "position": i + 1, "residue": residue,
            "zone": run.topology.zones[i] if i < len(run.topology.zones) else "",
            "conservation": _fmt(cons.conservation[i]),
            "entropy": _fmt(cons.entropy[i]),
            "identity": _fmt(cons.identity[i]),
            "gap_frac": _fmt(cons.gap_frac[i], 3),
            "consensus": cons.consensus[i],
            "combined_z": _fmt(prof.combined[i], 3),
            "parker": _fmt(prof.profiles["parker"][i], 3),
            "emini": _fmt(prof.profiles["emini"][i], 3),
            "flexibility": _fmt(prof.profiles["flexibility"][i]),
            "kolaskar_tongaonkar": _fmt(prof.profiles["kolaskar_tongaonkar"][i]),
            "chou_fasman_turn": _fmt(prof.profiles["chou_fasman_turn"][i]),
            "kyte_doolittle": _fmt(prof.hydropathy[i], 3),
            "tcell_promiscuity": _fmt(tcell_track[i], 3) if tcell_track is not None else "",
            "in_epitope": epi_mask[i],
        })
    _write_tsv(path, columns, rows)


def write_peptide_fasta(runs: Sequence[AntigenRun], path: Path, limit: Optional[int] = None
                        ) -> int:
    allep = [e for r in runs for e in r.epitopes]
    allep.sort(key=lambda e: -e.composite)
    if limit:
        allep = allep[:limit]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        for i, e in enumerate(allep, start=1):
            fh.write(
                f">episieve_{i:04d}|{e.virus}|{e.gene}|{e.start}-{e.end}"
                f"|composite={e.composite:.4f}|conservation={e.conservation:.4f}"
                f"|zone={e.zone}\n{e.peptide}\n"
            )
    return len(allep)


# --- figures --------------------------------------------------------------

_ZONE_COLOURS = {
    "ectodomain": "#dff0e4", "signal": "#f6dede", "tm": "#e6ddf2",
    "cytoplasmic": "#fdeccd", "buried": "#e8e8e8", "excluded": "#ededed",
    "unknown": "#f4f4f4",
}


# Every file this package writes carries the author in its own metadata, so
# that a figure or a page separated from the run directory still names who
# produced it. The key a writer accepts is not the same everywhere: the PNG
# writer takes arbitrary tEXt keywords, the PDF and PostScript writers take
# the entries of the document information dictionary, and the SVG writer
# takes Dublin Core terms and raises on anything outside them. A new output
# format is given its key here rather than at the call site, so that adding
# one does not mean remembering this.
_AUTHOR_KEY = {".png": "Author", ".pdf": "Author", ".ps": "Creator",
               ".eps": "Creator", ".svg": "Creator"}


def file_metadata(path: Path) -> Dict[str, str]:
    """The author of a file about to be written, keyed as its writer wants.

    Empty for a format with no metadata of its own, and the caller then
    passes no metadata at all: several writers raise on the keyword rather
    than ignore an empty mapping.
    """
    key = _AUTHOR_KEY.get(path.suffix.lower())
    return {key: __author__} if key else {}


def plot_antigen(run: AntigenRun, path: Path, dpi: int = 150) -> bool:
    """Four-panel figure: topology, combined propensity with calls,
    conservation, and T-cell promiscuity. Returns False if matplotlib is
    unavailable."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
    except Exception:
        return False

    cons = run.conservation
    prof = run.profiles
    n = len(cons.reference_seq)
    x = np.arange(1, n + 1)
    has_tcell = run.tcell is not None and run.tcell.available
    n_panels = 4 if has_tcell else 3

    fig, axes = plt.subplots(
        n_panels, 1, figsize=(11, 2.1 * n_panels + 1.2), sharex=True,
        gridspec_kw={"height_ratios": [0.5] + [1] * (n_panels - 1), "hspace": 0.18},
    )

    # --- panel 1: topology zones
    ax = axes[0]
    zones = run.topology.zones
    start = 0
    for i in range(1, n + 1):
        if i == n or zones[i] != zones[start]:
            ax.axvspan(start + 1, i, color=_ZONE_COLOURS.get(zones[start], "#f4f4f4"))
            start = i
    ax.set_yticks([])
    ax.set_ylabel("topology", rotation=0, ha="right", va="center", fontsize=9)
    present = [z for z in ("ectodomain", "signal", "tm", "cytoplasmic", "buried", "excluded", "unknown")
               if z in set(zones)]
    ax.legend(handles=[Patch(facecolor=_ZONE_COLOURS[z], label=z) for z in present],
              ncol=len(present), fontsize=7, loc="lower center",
              bbox_to_anchor=(0.5, 1.15), frameon=False)

    # --- panel 2: combined propensity + called epitopes
    ax = axes[1]
    ax.plot(x, prof.combined, lw=0.9, color="#1f4e79")
    ax.axhline(0, color="#999999", lw=0.6, ls=":")
    for e in run.epitopes:
        ax.axvspan(e.start, e.end, color="#f2a65a", alpha=0.45, lw=0)
    # Label the strongest calls, skipping any whose label would collide with
    # one already placed, since crowded antigens print overlapping text.
    label_halfwidth = max(n * 0.035, 12)
    placed: List[float] = []
    top = prof.combined.max()
    for e in run.epitopes[:8]:
        centre = (e.start + e.end) / 2
        if any(abs(centre - p) < label_halfwidth for p in placed):
            continue
        ax.annotate(f"{e.start}-{e.end}", xy=(centre, top), fontsize=6,
                    ha="center", va="bottom", color="#8a4b08")
        placed.append(centre)
        if len(placed) >= 5:
            break
    ax.set_ylabel("B-cell\ncombined (z)", fontsize=9)
    ax.set_ylim(prof.combined.min() - 0.3, top + 1.0)

    # --- panel 3: conservation
    ax = axes[2]
    # Viral surface antigens sit near 1.0 almost everywhere, so a 0-1 axis
    # renders as a solid block. Zoom to the observed range so that the
    # variable positions, where escape occurs, stay legible.
    lo = float(cons.conservation.min())
    floor = max(0.0, min(lo - 0.02, 0.95))
    ax.fill_between(x, cons.conservation, floor, color="#2e7d5b", alpha=0.65, lw=0)
    ax.set_ylim(floor, 1.005)
    ax.set_ylabel(f"conservation\n(n={cons.depth})", fontsize=9)

    # --- panel 4: T-cell promiscuity
    if has_tcell:
        ax = axes[3]
        track = run.tcell.combined_promiscuity()
        ax.fill_between(x, track, color="#7b4397", alpha=0.6, lw=0)
        ax.set_ylabel("MHC\npromiscuity", fontsize=9)

    axes[-1].set_xlabel(f"residue position ({cons.reference_id})", fontsize=9)
    axes[-1].set_xlim(1, n)
    for ax in axes:
        ax.tick_params(labelsize=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    fig.suptitle(
        f"{run.virus.name} - {run.antigen.name} ({run.antigen.gene}, "
        f"{run.antigen.reference}, {n} aa)",
        fontsize=11, y=0.985,
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    meta = file_metadata(path)
    extra = {"metadata": meta} if meta else {}
    fig.savefig(path, dpi=dpi, bbox_inches="tight", **extra)
    plt.close(fig)
    return True


# --- HTML report ----------------------------------------------------------

_CSS = """
body{font:14px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif;
margin:0 auto;max-width:1180px;padding:28px;color:#1a1a1a}
h1{font-size:23px;margin:0 0 4px} h2{font-size:17px;margin:30px 0 10px;
border-bottom:1px solid #e2e2e2;padding-bottom:5px} h3{font-size:14px;margin:22px 0 7px}
.sub{color:#666;font-size:12px;margin-bottom:20px}
table{border-collapse:collapse;width:100%;font-size:12px;margin:10px 0 18px}
th,td{border:1px solid #e0e0e0;padding:4px 7px;text-align:left}
th{background:#f6f7f9;font-weight:600} tr:nth-child(even) td{background:#fbfbfc}
td.num{text-align:right;font-variant-numeric:tabular-nums}
code,.pep{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:11.5px}
.pep{letter-spacing:.4px}
.note{background:#fff8e6;border-left:3px solid #e0a800;padding:9px 12px;font-size:12px;margin:12px 0}
.zone{display:inline-block;padding:1px 6px;border-radius:3px;font-size:11px}
img{max-width:100%;border:1px solid #e8e8e8;margin:10px 0}
.meta{font-size:12px;color:#555}
"""


def _zone_span(zone: str) -> str:
    colour = _ZONE_COLOURS.get(zone, "#f4f4f4")
    return f'<span class="zone" style="background:{colour}">{html.escape(zone)}</span>'


def write_html(
    runs: Sequence[AntigenRun], path: Path, cfg: RunConfig,
    *, figures: Optional[Dict[str, str]] = None, top_n: int = 25,
) -> None:
    figures = figures or {}
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    out: List[str] = [
        "<!doctype html><html><head><meta charset='utf-8'>",
        f"<meta name='author' content='{html.escape(__author__)}'>",
        "<title>EpiSieve report</title>", f"<style>{_CSS}</style></head><body>",
        "<h1>EpiSieve: respiratory virus epitope screen</h1>",
        f"<div class='sub'>EpiSieve {html.escape(__version__)} &middot; {now} &middot; "
        f"{len(runs)} antigen(s) screened &middot; {html.escape(__author__)}</div>",
    ]

    # --- antigen ranking
    summaries = sorted((r.summary for r in runs), key=lambda s: -s.antigen_score)
    out.append("<h2>Antigen ranking</h2>")
    out.append("<table><tr><th>#</th><th>Virus</th><th>Antigen</th><th>Role</th>"
               "<th>Reference</th><th class='num'>aa</th><th class='num'>n seq</th>"
               "<th class='num'>Mean cons.</th><th class='num'>Epitopes</th>"
               "<th class='num'>Best</th><th class='num'>Score</th></tr>")
    for i, s in enumerate(summaries, start=1):
        out.append(
            f"<tr><td class='num'>{i}</td><td>{html.escape(s.virus_name)}</td>"
            f"<td>{html.escape(s.antigen_name)} <code>{html.escape(s.gene)}</code></td>"
            f"<td>{html.escape(s.role)}</td><td><code>{html.escape(s.reference)}</code></td>"
            f"<td class='num'>{s.length}</td><td class='num'>{s.n_homologues}</td>"
            f"<td class='num'>{s.mean_conservation:.3f}</td>"
            f"<td class='num'>{s.n_epitopes}</td>"
            f"<td class='num'>{s.best_composite:.3f}</td>"
            f"<td class='num'><b>{s.antigen_score:.3f}</b></td></tr>"
        )
    out.append("</table>")

    # --- top epitopes overall
    allep = sorted((e for r in runs for e in r.epitopes), key=lambda e: -e.composite)
    out.append(f"<h2>Top {min(top_n, len(allep))} candidate epitopes</h2>")
    out.append(_epitope_table(allep[:top_n], with_source=True))

    # --- per antigen detail
    out.append("<h2>Per-antigen detail</h2>")
    for run in sorted(runs, key=lambda r: -r.summary.antigen_score):
        s = run.summary
        out.append(
            f"<h3>{html.escape(s.virus_name)} &mdash; {html.escape(s.antigen_name)} "
            f"(<code>{html.escape(s.gene)}</code>, {html.escape(s.reference)})</h3>"
        )
        out.append(
            f"<div class='meta'>{s.length} aa &middot; {s.n_homologues} sequences &middot; "
            f"alignment: {html.escape(s.alignment_method)} &middot; "
            f"topology: {html.escape(run.topology.source)} "
            f"({html.escape(s.topology)}) &middot; "
            f"accessible {s.accessible_fraction*100:.0f}%</div>"
        )
        # The structural evidence, named per antigen. Without this the reader
        # can see that accessibility was measured but not on what, and cannot
        # tell a structure of the antigen from a relative's standing in for it.
        out.append(f"<div class='meta'>structure: "
                   f"{html.escape(structure_mod.summary(run.structure))}</div>")
        if run.shield is not None:
            out.append(f"<div class='meta'>glycan: "
                       f"{html.escape(run.shield.summary())}</div>")
        if run.antigen.note:
            out.append(f"<div class='meta'><i>{html.escape(run.antigen.note)}</i></div>")
        for w in run.warnings:
            out.append(f"<div class='note'>{html.escape(w)}</div>")
        fig = figures.get(f"{s.virus}/{s.gene}")
        if fig:
            out.append(f"<img src='{html.escape(fig)}' alt='profiles'>")
        out.append(_epitope_table(run.epitopes[:12], with_source=False))
        if run.developability is not None:
            out.append("<h4>Developability</h4>")
            out.append(f"<div class='meta'>"
                       f"{html.escape(run.developability.summary())}</div>")
            out.append(_practical_table(run))
        if run.selfsim is not None:
            out.append(f"<div class='meta'>"
                       f"{html.escape(run.selfsim.summary())}</div>")
        if run.coverage is not None and run.coverage.results:
            out.append("<h4>Projected population coverage</h4>")
            out.append(f"<div class='meta'>"
                       f"{html.escape(run.coverage.summary())}</div>")
            out.append("<table><tr><th>Population</th>"
                       "<th class='num'>Coverage</th>"
                       "<th class='num'>Avg hits</th>"
                       "<th class='num'>PC90</th></tr>")
            for c in sorted(run.coverage.results, key=lambda c: -c.coverage):
                out.append(f"<tr><td>{html.escape(c.population)}</td>"
                           f"<td class='num'>{c.coverage:.1%}</td>"
                           f"<td class='num'>{c.average_hits:.2f}</td>"
                           f"<td class='num'>{c.pc90:.2f}</td></tr>")
            out.append("</table>")
        if run.patches:
            out.append("<h4>Conformational patches</h4>")
            out.append(f"<div class='meta'>{html.escape(run.patches.summary())}"
                       "</div>")
            out.append(_patch_table(run.patches[:10]))

    out.append("<h2>Methods</h2>")
    out.append(f"<p style='font-size:12.5px'>{html.escape(methods_text(cfg, runs))}</p>")
    out.append(
        f"<div class='sub' style='margin-top:2.4em;border-top:1px solid #ddd;"
        f"padding-top:0.8em'>EpiSieve {html.escape(__version__)} &middot; "
        f"&copy; 2026 {html.escape(__author__)} &middot; MIT License</div>"
    )
    out.append("</body></html>")

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(out))


def _practical_table(run: AntigenRun) -> str:
    """Liabilities and physical properties per candidate, as cautions.

    Shown beside the ranking rather than inside it: nothing here changes the
    order, because there is no label set against which a developability term
    could be measured.
    """
    rows = ["<table><tr><th>Position</th><th>Peptide</th>"
            "<th class='num'>pI</th><th class='num'>charge</th>"
            "<th class='num'>GRAVY</th><th>Liabilities</th>"
            "<th>Human match</th><th>Cautions</th></tr>"]
    for prof in run.developability.profiles:
        epitope = next((e for e in run.epitopes
                        if e.start == prof.start and e.end == prof.end), None)
        sim = _sim_for(run, epitope) if epitope is not None else None
        motifs = ", ".join(str(x) for x in prof.liabilities
                           if x.severity == "high") or "&ndash;"
        if sim is None:
            human = "&ndash;"
        elif sim.self_length:
            excess = sim.self_excess
            human = (f"{sim.self_length} aa"
                     + (f" ({excess:+.1f} vs shuffled)" if excess == excess
                        else ""))
        else:
            human = "none"
        notes = "; ".join(prof.notes()) or "&ndash;"
        rows.append(
            f"<tr><td class='num'>{prof.start}&ndash;{prof.end}</td>"
            f"<td class='pep'>{html.escape(prof.peptide)}</td>"
            f"<td class='num'>{prof.isoelectric_point:.1f}</td>"
            f"<td class='num'>{prof.net_charge:+.1f}</td>"
            f"<td class='num'>{prof.gravy:+.2f}</td>"
            f"<td style='font-size:11px'>{motifs}</td>"
            f"<td style='font-size:11px'>{human}</td>"
            f"<td style='font-size:11px'>{html.escape(notes)}</td></tr>")
    rows.append("</table>")
    return "".join(rows)


def _patch_table(patches: Sequence) -> str:
    out = ["<table><tr><th>#</th><th>Segments</th><th class='num'>aa</th>",
           "<th class='num'>seg</th><th class='num'>&#8491;&sup2;</th>",
           "<th class='num'>Cons.</th><th class='num'>Access.</th>",
           "<th class='num'>Shield</th><th class='num'>Score</th></tr>"]
    for i, p in enumerate(patches, start=1):
        out.append(
            f"<tr><td class='num'>{i}</td><td><code>{html.escape(p.label)}</code></td>"
            f"<td class='num'>{len(p.residues)}</td>"
            f"<td class='num'>{p.n_segments}</td>"
            f"<td class='num'>{p.area:.0f}</td>"
            f"<td class='num'>{p.conservation:.3f}</td>"
            f"<td class='num'>{p.accessibility:.3f}</td>"
            f"<td class='num'>{p.shielding:.2f}</td>"
            f"<td class='num'><b>{p.composite:.3f}</b></td></tr>"
        )
    out.append("</table>")
    return "".join(out)


def _epitope_table(epitopes: Sequence, with_source: bool) -> str:
    if not epitopes:
        return "<p class='meta'>No candidate epitopes passed the filters.</p>"
    head = ["#"]
    if with_source:
        head += ["Virus", "Gene"]
    head += ["Position", "Peptide", "Zone", "Cons.", "Antigenicity",
             "Access.", "T-cell", "Methods", "Composite"]
    rows = ["<table><tr>" + "".join(f"<th>{h}</th>" for h in head) + "</tr>"]
    for i, e in enumerate(epitopes, start=1):
        cells = [f"<td class='num'>{i}</td>"]
        if with_source:
            cells.append(f"<td>{html.escape(e.virus_name)}</td>")
            cells.append(f"<td><code>{html.escape(e.gene)}</code></td>")
        tc = e.components.get("tcell")
        cells += [
            f"<td class='num'>{e.start}&ndash;{e.end}</td>",
            f"<td class='pep'>{html.escape(e.peptide)}</td>",
            f"<td>{_zone_span(e.zone)}</td>",
            f"<td class='num'>{e.conservation:.3f}</td>",
            f"<td class='num'>{e.components['antigenicity']:.3f}</td>",
            f"<td class='num'>{e.components['accessibility']:.3f}</td>",
            f"<td class='num'>{'' if tc is None else f'{tc:.3f}'}</td>",
            f"<td class='num'>{e.n_methods_supporting}/5</td>",
            f"<td class='num'><b>{e.composite:.3f}</b></td>",
        ]
        rows.append("<tr>" + "".join(cells) + "</tr>")
    rows.append("</table>")
    return "".join(rows)


def _listed(items: Sequence[str]) -> str:
    items = list(items)
    if len(items) <= 1:
        return items[0] if items else ""
    if len(items) == 2:
        return f"{items[0]} and {items[1]}"
    return ", ".join(items[:-1]) + f" and {items[-1]}"


def _subjects(runs: Sequence[AntigenRun]) -> str:
    """The antigens named with their accessions, for the Methods paragraph.

    A methods paragraph that does not say which sequences were screened cannot
    be used as one. Beyond ten antigens the list is replaced by a pointer to
    the table that carries them, which is where a reader would look anyway.
    """
    named = [
        (f"the supplied sequence {r.antigen.reference}" if r.virus.key == "user"
         else f"{r.virus.name} {r.antigen.gene} ({r.antigen.reference})")
        for r in runs
    ]
    if not named:
        return ""
    if len(named) > 10:
        return (f"{len(named)} antigens were screened; each is named with its "
                "reference accession in antigens.tsv.")
    return f"The antigens screened were {_listed(named)}."


def methods_text(cfg: RunConfig, runs: Sequence[AntigenRun]) -> str:
    """A Methods paragraph recording what was actually run."""
    align_methods = sorted({r.alignment.method for r in runs})
    def _topo_source(run: AntigenRun) -> str:
        src = run.topology.source
        if src.startswith("UniProt"):
            return "UniProtKB"
        # The span itself belongs in its own clause, not in a list of sources:
        # "UniProtKB, catalogued surface span 70-866" reads as two databases.
        if src.startswith("catalogued"):
            return "a catalogued surface span"
        return src

    topo_sources = sorted({_topo_source(r) for r in runs})
    spanned = [r for r in runs if r.antigen.surface_span is not None]
    depths = [r.conservation.depth for r in runs]
    eff = [r.conservation.effective_depth for r in runs]
    tcell_runs = [r for r in runs if r.tcell and r.tcell.available]
    structured = [r for r in runs if r.structure is not None]
    shielded = [r for r in runs if r.shield is not None]
    cohorted = [r for r in runs if r.drift is not None]
    patched = [r for r in runs if r.patches]
    developable = [r for r in runs if r.developability is not None]
    # A self-similarity holder is also created for the panel cross-reactivity
    # pass alone, whose human fields are at their defaults. Writing the human
    # sentence from one of those reports "0 proteins" and an empty chance-rate
    # list, which reads as a measured absence of mimicry rather than as a
    # screen that was not run.
    mimicry = [r for r in runs
               if r.selfsim is not None and r.selfsim.human_screened]
    panelled = [r for r in runs if r.selfsim is not None
                and any(rep.cross_antigen for rep in r.selfsim.reports)]
    covered = [r for r in runs if r.coverage is not None and r.coverage.results]

    parts = [
        f"Candidate antigens and epitopes were screened with EpiSieve v{__version__} "
        f"(Python {platform.python_version()}).",
        _subjects(runs),
        "For each antigen, the RefSeq reference protein was retrieved from NCBI and "
        "homologous sequences of the same protein were harvested from the NCBI protein "
        f"database (up to {cfg.retmax} records per antigen, retained within "
        f"{'%.0f' % (100 * 0.25)}% of the reference length and de-duplicated; "
        f"n = {min(depths) if depths else 0}-{max(depths) if depths else 0} "
        "sequences per antigen).",
        f"Sequences were aligned ({', '.join(align_methods)}) and per-residue "
        "conservation was computed as 1 - H/H_max, where H is the Shannon entropy of "
        "the aligned column and H_max = log2(min(20, n_observed)).",
        ("Sequences were weighted by the position-based scheme of Henikoff and "
         "Henikoff (1994) and entropy normalised by the Kish effective sample "
         f"size rather than the record count (N_eff = "
         f"{min(eff) if eff else 0:.0f}-{max(eff) if eff else 0:.0f} for raw "
         f"depths of {min(depths) if depths else 0}-"
         f"{max(depths) if depths else 0})."
         if cfg.weighted_conservation else
         "Sequences were counted equally, without a redundancy correction."),
        "Linear B-cell epitope propensity was computed from five published scales: "
        "Parker hydrophilicity (window 7), Emini surface accessibility (window 6), "
        "normalised flexibility (Vihinen et al. 1994, window 9), "
        "Kolaskar-Tongaonkar antigenicity "
        "(window 7) and Chou-Fasman beta-turn propensity (window 7), each converted "
        "to a robust z-score (median/MAD) and combined as a weighted mean, then "
        "re-standardised.",
        (f"Candidate regions were called above the {cfg.percentile:.0f}th percentile "
         if cfg.percentile is not None else
         f"Candidate regions were called above a combined z of {cfg.threshold:.2f} ")
        + f"of the combined profile, requiring {cfg.min_length}-{cfg.max_length} "
        f"contiguous residues and merging calls separated by at most {cfg.merge_gap} "
        "residues.",
        f"Membrane topology was taken from {', '.join(topo_sources)}; regions that were "
        "not surface-accessible (signal peptide, transmembrane anchor or cytoplasmic "
        f"domain covering more than {100*(1-cfg.min_accessible_fraction):.0f}% of the "
        "region) were excluded." if cfg.require_accessible else
        f"Membrane topology was taken from {', '.join(topo_sources)} and reported "
        "but not used to filter candidates.",
    ]
    if spanned:
        parts.append(
            "For "
            + _listed([f"{r.virus.name} {r.antigen.gene} "
                       f"({r.antigen.surface_span[0]}-{r.antigen.surface_span[1]})"
                       for r in sorted(spanned, key=lambda r: (r.virus.key,
                                                               r.antigen.gene))])
            + " the surface was taken from the catalogued span rather than the "
            "curated feature table, because the UniProt topology of a "
            "structural polyprotein describes the infected cell and not the "
            "particle: the precursor is cytosolic throughout replication while "
            "the capsid proteins cleaved out of it form the exterior.")
    if cohorted:
        parts.append(
            "Collection dates were read from the GenBank source feature and "
            "sequences split into a recent cohort, spanning the "
            f"{cfg.recent_span} years to the newest date present, and a "
            "historical one; the loss of conservation in the recent cohort "
            "relative to the historical one was applied as a multiplicative "
            f"penalty ({len(cohorted)} of {len(runs)} antigens had enough "
            "dated records to be split)."
        )
    if structured:
        pdbs = ", ".join(sorted(
            f"{r.virus.key}/{r.antigen.gene} {r.structure.record.pdb_id.upper()}"
            f" ({r.structure.record.conformation})" for r in structured))
        parts.append(
            "Where a structure of the antigen was available, surface exposure was "
            "measured from coordinates rather than inferred: relative solvent "
            "accessibility by the Shrake-Rupley algorithm divided by the "
            "theoretical maximum of Tien et al. (2013), and the CX protrusion "
            "index of Pintar et al. (2002) at a 10 A radius, both standardised "
            "within the structure by median and median absolute deviation and "
            "combined as a weighted geometric mean (0.65 and 0.35). Residues were "
            "mapped to UniProt positions through the SIFTS cross-reference of the "
            "updated mmCIF; chains not mapping to the antigen were removed before "
            f"calculation. Structures used: {pdbs}."
        )
        transferred = [r for r in structured
                       if r.structure.record.homology is not None
                       and not r.structure.record.homology.own_accession]
        renumbered = [r for r in structured
                      if r.structure.record.homology is not None
                      and r.structure.record.homology.own_accession]
        if renumbered:
            parts.append(
                f"For {len(renumbered)} antigen(s) the UniProt entry the "
                "coordinates are deposited under annotates a different isolate "
                "from the RefSeq reference, so residue numbers were carried "
                "onto the reference through a global alignment of the two "
                "rather than taken to coincide ("
                + "; ".join(
                    f"{r.virus.key}/{r.antigen.gene}, "
                    f"{r.structure.record.homology.template}, "
                    f"{100.0 * r.structure.record.homology.identity:.1f}% identity"
                    for r in sorted(renumbered,
                                    key=lambda r: (r.virus.key, r.antigen.gene)))
                + ").")
        if transferred:
            detail = "; ".join(
                f"{r.virus.key}/{r.antigen.gene} from "
                f"{r.structure.record.homology.template} "
                f"({100.0 * r.structure.record.homology.identity:.0f}% identity)"
                for r in sorted(transferred,
                                key=lambda r: (r.virus.key, r.antigen.gene)))
            parts.append(
                f"For {len(transferred)} of {len(structured)} antigens no "
                "structure is deposited under the antigen's own accession, and "
                "exposure was read from a close relative instead: the "
                "relative's sequence was aligned globally to the reference "
                "(BLOSUM62, gap -11/-1, free terminal gaps) and the alignment "
                "composed with the entry's SIFTS table, so that accessibility, "
                "protrusion, shielding and patches were all computed in the "
                "antigen's own numbering. Templates below 60% identity, or "
                "aligning over less than half the reference, were refused. "
                f"Transfers used: {detail}."
            )
        guessed = [r for r in structured
                   if r.structure.record.predicted is not None]
        if guessed:
            detail = "; ".join(
                f"{r.virus.key}/{r.antigen.gene} from "
                f"{r.structure.record.predicted}, mean pLDDT "
                f"{r.structure.record.model_plddt:.1f} over the model and "
                f"{r.structure.record.mean_plddt:.1f} over the residues used"
                for r in sorted(guessed,
                                key=lambda r: (r.virus.key, r.antigen.gene)))
            floor = guessed[0].structure.record.min_plddt
            parts.append(
                f"For {len(guessed)} of {len(structured)} antigens neither "
                "the antigen's own accession nor a curated relative has a "
                "deposited structure, and exposure was read from an AlphaFold "
                "model instead. This is a prediction and not a measurement, "
                "and it is reported as its own tier for that reason. Residues "
                f"below pLDDT {floor:.0f}, AlphaFold's confident boundary "
                "(Jumper et al. 2021; Tunyasuvunakool et al. 2021), were "
                "treated as unmodelled and fell back to propensity, but only "
                "after the surface had been computed, since a low-confidence "
                "neighbour still occludes its surroundings in the model that "
                "was built. The deposited models are monomers, so every "
                "interface the assembled antigen buries reads as exposed; "
                "glycan shielding was therefore taken from sequence and no "
                "conformational patch was grown on a predicted model. "
                "Agreement between the predicted and the experimental "
                "exposure track, measured on the antigens that have both, is "
                f"reported in docs/BENCHMARK.md. Models used: {detail}."
            )
    if cfg.min_conservation is not None:
        parts.append(
            "Candidate regions whose mean weighted conservation fell below "
            f"{cfg.min_conservation:.0%} were discarded before ranking. The "
            "floor is a constraint and not a reweighting: conservation already "
            "carries the largest single weight in the composite, but a "
            "weighted geometric mean lets an exposed, strongly antigenic loop "
            "stay competitive while being among the most variable stretches of "
            "the antigen."
        )
    escaped = [r for r in runs
               if r.escape_sites is not None and r.escape_sites.available]
    if escaped:
        n_pos = sum(len(r.escape_sites.positions) for r in escaped)
        frac = escaped[0].escape_sites.max_fraction
        parts.append(
            "Candidates overlapping positions at which antibody escape or "
            "binding loss has been reported were discarded. The positions were "
            "taken from IEDB discontinuous B-cell records that cite no PDB "
            f"entry ({n_pos} positions across {len(escaped)} "
            f"antigen{'s' if len(escaped) != 1 else ''}), which are mutagenesis "
            "and escape-selection results rather than antibody footprints, "
            "renumbered onto the reference by the offset that reconciles each "
            "record's residues with it; a candidate was dropped above "
            f"{frac:.0%} annotated residues. Because the filter is defined on "
            "these records it cannot be validated against them, and the "
            "escape-annotation benchmark is reported for the unfiltered "
            "shortlist."
        )
    if shielded:
        n_sites = sum(r.shield.n_sites for r in shielded)
        n_annotated = sum(1 for r in shielded for st in r.shield.sites
                          if st.observed)
        # Only antigens whose shield was projected from coordinates may be
        # described as having had a cone projected. The clause used to be
        # written for every run, so a run with no structure - an install
        # without Biopython, or an antigen with nothing deposited - reported a
        # geometric calculation that had not been performed.
        modelled = [r for r in shielded if r.shield.source.startswith("structure")]
        clause = ("N-glycosylation sequons (Asn-X-Ser/Thr, X not proline) were "
                  f"located and weighted by an occupancy prior ({n_sites} "
                  f"sequons across {len(shielded)} "
                  f"antigen{'s' if len(shielded) != 1 else ''})")
        if n_annotated:
            clause += (f", of which {n_annotated} coincide with an N-linked "
                       "glycosylation feature in the antigen's UniProtKB entry "
                       "and are reported as observed rather than predicted; "
                       "the annotation does not enter the occupancy prior, "
                       "because a site is annotated when it has been studied")
        if modelled:
            clause += (
                f". For the {len(modelled)} antigen"
                f"{'s' if len(modelled) != 1 else ''} with coordinates, "
                "shielding was projected as a distance-graded cone of 120 "
                "degrees half-angle about the local outward surface normal, "
                "falling from full within 8 A of the asparagine side chain to "
                "zero at 18 A")
        if len(modelled) < len(shielded):
            clause += (
                f". For the remaining {len(shielded) - len(modelled)}, with no "
                "coordinates, only the sequon triplet itself was marked, since "
                "a linear window would mask residues far away in space while "
                "missing those the fold brings close")
        clause += "."
        parts.append(
            clause
            + (" Shielding was applied as a multiplicative penalty."
               if cfg.apply_glycan_penalty else
               " Shielding was reported for each candidate but not applied to the "
               "composite score, because it does not predict which exposed "
               "residues antibodies reach when measured against antibody "
               "footprints from solved complexes.")
        )
    if patched:
        first = patched[0].patches
        n_patches = sum(len(r.patches) for r in patched)
        parts.append(
            "Conformational epitope patches were grown on the solved surface "
            "independently of the linear screen. Every solvent-exposed residue "
            f"(RSA >= {structure_mod.RSA_EXPOSED:.2f}) inside the ectodomain was "
            "taken as a seed and the nearest "
            f"{first.size} residues of RSA >= {patch_mod.PATCH_MEMBER_RSA:.2f} "
            f"within {first.radius:.0f} A and within a cone of "
            f"{first.half_angle:.0f} degrees half-angle about the local outward "
            "surface normal were assigned to it; patches sharing more than "
            f"{100 * patch_mod.PATCH_MAX_OVERLAP:.0f}% of their residues with a "
            "better-scoring patch were discarded as the same site seen from a "
            "neighbouring seed. The radius and the residue count are the median "
            "centroid-to-edge distance (17.7 A) and the median size (17 "
            "residues) of 772 antibody footprints curated from solved "
            "SARS-CoV-2 spike complexes, so patch geometry is matched to "
            "measured paratope dimensions rather than chosen. Patches were "
            "scored on conservation and measured accessibility only, with no "
            "propensity term, since a discontinuous site has no sequence window "
            f"for the scales to act on ({n_patches} patches across "
            f"{len(patched)} antigen{'s' if len(patched) != 1 else ''})."
        )
    if tcell_runs:
        res = tcell_runs[0].tcell
        parts.append(
            f"MHC binding was predicted with the IEDB Analysis Resource "
            f"({res.method}) across {len(res.alleles_i)} class I and "
            f"{len(res.alleles_ii)} class II reference alleles; peptides with a "
            "predicted percentile rank at or below 1.0 (class I) or 5.0 (class II) "
            "were retained and reduced to a per-residue allele-promiscuity track."
        )
    else:
        parts.append(
            "T-cell MHC binding prediction was not included in this run, so epitopes "
            "were ranked on conservation, B-cell propensity and surface accessibility "
            "alone."
        )
    if developable:
        n_high = sum(p.n_high for r in developable
                     for p in r.developability.profiles)
        structured_ss = [r for r in developable if r.developability.has_structure]
        enr = [r.developability.enrichment("high") for r in developable]
        enr = [x for x in enr if x == x]
        parts.append(
            "Each candidate was profiled for chemical liabilities using the "
            "motif table and severity tiers of Satława et al. (2024): Asn "
            "deamidation (NG, NS at high severity; NA, NH, NN, NT at medium; "
            "SN, TN, KN at low), Asp isomerisation (DD, DG, DH, DS, DT), "
            "Asp-Pro cleavage, Thr-Ser cleavage, Met and Trp oxidation, "
            "N-linked sequons and integrin-binding motifs "
            f"({n_high} high-severity hit(s) across {len(developable)} "
            "antigen(s)"
            + (f", {np.mean(enr):.2f} times the per-residue rate over the "
               "whole antigen" if enr else "")
            + "). The two cysteine rules of that table are defined on "
            "antibody numbering and were replaced by a measurement: "
            "disulfides were located in the solved model from sulfur-sulfur "
            "distances below 2.5 A, and a cysteine whose native partner lies "
            "outside the candidate was reported as carrying a free thiol "
            f"({len(structured_ss)} antigen(s) had coordinates for this). "
            "Isoelectric point and net charge at pH 7.4 use the Bjellqvist "
            "pKa set, hydropathy the Kyte-Doolittle scale and aromaticity "
            "the Lobry-Gautier definition, as implemented in Biopython. None "
            "of these quantities enters the composite score; they are "
            "reported beside it.")
    if mimicry:
        rates = mimicry[0].selfsim.chance_rates
        longest = max((rep.self_length for r in mimicry
                       for rep in r.selfsim.reports), default=0)
        parts.append(
            "Candidates were screened for mimicry of human protein sequence "
            f"against {mimicry[0].selfsim.proteome} "
            f"({mimicry[0].selfsim.n_proteins} proteins, "
            f"{mimicry[0].selfsim.n_residues / 1e6:.2f} million residues). "
            "The longest identical stretch was found exactly, by enumerating "
            "and extending every occurrence of every k-mer of the threshold "
            "length, and compared with a null obtained by permuting each "
            "candidate's own residues, which holds length and composition "
            "fixed. The contiguous-identity criterion of the FAO/WHO "
            "consultation of 2001 requires calibration rather than quotation: "
            "uniformly random k-mers match this proteome at "
            + ", ".join(f"{k} residues {v:.1%}" for k, v in sorted(rates.items()))
            + f". The longest identical stretch observed was {longest} "
            "residues. The 35 % identity over 80 residues criterion cannot "
            "apply to an epitope-sized peptide and was not used.")
    if panelled:
        longest = max((rep.cross_length for r in panelled
                       for rep in r.selfsim.reports), default=0)
        floor = panelled[0].selfsim.floor
        parts.append(
            "Candidates were also compared with the other antigens screened "
            "in the same run, by the same exact-match search, so that a "
            "peptide shared between two members of a multivalent panel is "
            f"visible before synthesis ({len(panelled)} antigen(s) with a "
            f"match of {floor} residues or more; longest identical stretch "
            f"{longest} residues).")
    if covered:
        pops = max(len(r.coverage.results) for r in covered)
        parts.append(
            "Projected population coverage was computed by the method of Bui "
            "et al. (2006) from user-supplied HLA genotypic frequencies: "
            "allele frequencies were normalised per locus, every diploid "
            "combination was assigned its phenotypic frequency and its epitope "
            "hit count, homozygous combinations counting one allele's "
            "epitopes rather than two, and loci were combined by convolution "
            "under an assumption of linkage equilibrium. Coverage is the "
            "probability of at least one epitope/HLA combination, and PC90 "
            "the number of combinations reached by 90 % of the population "
            f"({pops} population(s))."
            + "".join(f" {r.summary.virus}/{r.summary.gene}: "
                      f"{r.coverage.summary()}." for r in covered))

    sources = sorted({e.accessibility_source.split(":")[0]
                      for r in runs for e in r.epitopes})
    acc_text = ("measured from coordinates where the region was modelled and "
                "inferred from the standardised log Emini probability otherwise"
                if sources == ["propensity", "structure"] else
                "measured from coordinates" if sources == ["structure"] else
                "the logistic of the standardised log Emini probability")
    parts.append(
        "Epitopes were ranked by a weighted geometric mean of conservation, "
        "antigenicity (logistic of the combined propensity z-score), surface "
        f"accessibility ({acc_text}) and (where available) MHC promiscuity, "
        "multiplied by a Kyte-Doolittle hydropathy penalty"
        + (" and an antigenic drift penalty" if cohorted else "")
        + "; antigens were ranked by the mean composite score of their three best "
        "epitopes multiplied by the antigen's mean conservation. No parameter was "
        "fitted to the epitopes reported here."
    )
    return " ".join(p for p in parts if p)


def write_methods(cfg: RunConfig, runs: Sequence[AntigenRun], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(methods_text(cfg, runs) + "\n")
