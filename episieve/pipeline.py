# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""End-to-end pipeline: catalogue entry in, ranked epitopes out.

:func:`run_antigen` performs the whole chain for a single antigen (acquire,
align, score conservation, resolve topology, profile B-cell propensity, call
regions, optionally query IEDB, then score and rank) and returns an
:class:`AntigenRun`. :func:`run` loops over a selection of viruses and
antigens and collects the results.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from . import align as align_mod
from . import bcell, conservation, score as score_mod, tcell as tcell_mod, topology as topo_mod
from . import glycan as glycan_mod
from . import developability as dev_mod
from . import escape as escape_mod
from . import patch as patch_mod
from . import population as pop_mod
from . import selfsim as selfsim_mod
from . import structure as structure_mod
from . import predicted as predicted_mod
from . import transfer as transfer_mod
from . import weighting as weighting_mod
from .acquire import ncbi as ncbi_mod
from .acquire import AntigenSequences, acquire_antigen
from .catalog import Antigen, Virus, oligomer_for, uniprot_for

# Which optional import each package name comes from, so that a missing
# dependency is reported as something the reader can act on. A bare
# "No module named 'Bio'" in a notes column told a user that the structural
# tier - the one component the benchmark shows to carry information - had
# been skipped, without telling them why or what to do, and the console said
# nothing at all.
_PACKAGE_FOR_MODULE = {
    "Bio": "biopython",
    "matplotlib": "matplotlib",
    "numpy": "numpy",
    "requests": "requests",
}


def _renumbering_carried(track: "structure_mod.StructureTrack") -> bool:
    """Did the antigen's own re-numbering place this exposure track?

    False for a relative's coordinates and for a predicted model: each
    replaces the map with one of its own, so a note saying exposure was
    re-numbered through the antigen's own entry would be false standing beside
    the note that names the tier actually used.
    """
    hom = track.record.homology
    return hom is not None and hom.own_accession


def _explain(exc: BaseException) -> str:
    """An exception as a sentence, naming the install when one is missing."""
    if isinstance(exc, ModuleNotFoundError) and exc.name:
        root = exc.name.split(".")[0]
        package = _PACKAGE_FOR_MODULE.get(root, root)
        return (f"{package} is not installed; run "
                f"`pip install {package}` and re-run")
    text = str(exc).strip()
    return text or exc.__class__.__name__


@dataclass
class RunConfig:
    """Everything the pipeline needs that is not the antigen itself."""

    provider: str = "ncbi"
    retmax: int = 400
    cache_dir: Optional[Path] = None
    ncbi_api_key: Optional[str] = None
    align_method: str = "auto"
    ebi_email: Optional[str] = None

    percentile: Optional[float] = 75.0
    threshold: float = 0.5
    # A hard floor on a region's mean conservation, off by default because the
    # value that is right depends on how wide a strain population the vaccine
    # has to cover. docs/BENCHMARK.md measures what each setting costs and
    # buys against the escape annotations.
    min_conservation: Optional[float] = None
    # Drop candidates that sit on positions antibody-escape mapping has
    # already flagged. Off by default: it needs a request to IEDB per antigen,
    # it applies only to antigens anyone has mapped, and on a heavily mapped
    # one it removes most of the shortlist. See episieve/escape.py for the
    # measurement that sets the fraction.
    avoid_escape: bool = False
    max_escape_fraction: float = escape_mod.DEFAULT_MAX_FRACTION
    min_length: int = 8
    max_length: int = 25
    merge_gap: int = 2

    use_topology: bool = True
    allow_topology_network: bool = True
    require_accessible: bool = True
    min_accessible_fraction: float = 0.6

    weighted_conservation: bool = True
    temporal: bool = True
    recent_span: int = 5

    use_structure: bool = True
    # When the antigen's own accession has nothing deposited, read exposure
    # from a curated relative instead of falling back to propensity.
    use_transfer: bool = True
    pdb_ids: Optional[Dict[str, str]] = None      # "virus/GENE" -> PDB id
    prefer_conformation: Optional[str] = "prefusion"
    use_glycan: bool = True
    glycan_cutoff: float = 0.5
    # A predicted model is the last structural tier, tried only when nothing
    # is deposited for the antigen and no relative is close enough. Off by
    # default: a prediction is a different kind of evidence from an
    # experiment, and docs/BENCHMARK.md reports what it agrees with before
    # anyone turns it on.
    use_predicted: bool = False
    # pLDDT below which a predicted residue is treated as unmodelled, so it
    # falls back to propensity instead of contributing a value the model does
    # not support.
    min_plddt: float = 70.0

    # Conformational patches need solved coordinates and a few seconds of
    # geometry per antigen, so they are asked for rather than always built.
    conformational: bool = False
    patch_limit: Optional[int] = 50

    # Reported, never folded into the ranking. Developability is pure
    # computation and costs nothing, so it is on; self-similarity needs an
    # 11 MB proteome download, so it is asked for.
    use_developability: bool = True
    use_selfsim: bool = False
    selfsim_shuffles: int = 20
    cross_reactivity: bool = True
    allele_frequencies: Optional[Path] = None
    # Shielding is always reported; this decides whether it reorders results.
    # See score.APPLY_GLYCAN_PENALTY for the measurement behind the default.
    apply_glycan_penalty: bool = score_mod.APPLY_GLYCAN_PENALTY

    with_tcell: bool = False
    alleles_i: Optional[Sequence[str]] = None
    alleles_ii: Optional[Sequence[str]] = None
    skip_class_ii: bool = False

    weights: Optional[Dict[str, float]] = None
    bcell_weights: Optional[Dict[str, float]] = None


@dataclass
class AntigenRun:
    """Everything produced for one antigen, kept together for reporting."""

    virus: Virus
    antigen: Antigen
    sequences: AntigenSequences
    alignment: align_mod.Alignment
    conservation: conservation.ConservationTrack
    topology: topo_mod.Topology
    profiles: bcell.BCellProfiles
    epitopes: List[score_mod.ScoredEpitope]
    summary: score_mod.ScoredAntigen
    structure: Optional[structure_mod.StructureTrack] = None
    shield: Optional[glycan_mod.GlycanShield] = None
    patches: Optional[patch_mod.PatchSet] = None
    developability: Optional[dev_mod.Developability] = None
    selfsim: Optional[selfsim_mod.SelfSimilarity] = None
    coverage: Optional[pop_mod.CoverageReport] = None
    cohorts: List[weighting_mod.Cohort] = field(default_factory=list)
    drift: Optional[Any] = None
    tcell: Optional[tcell_mod.TCellResult] = None
    escape_sites: Optional[escape_mod.EscapeSites] = None
    warnings: List[str] = field(default_factory=list)


def run_antigen(virus: Virus, antigen: Antigen, cfg: RunConfig) -> AntigenRun:
    warnings: List[str] = []

    seqs = acquire_antigen(
        virus, antigen, provider=cfg.provider, retmax=cfg.retmax,
        api_key=cfg.ncbi_api_key, cache_dir=cfg.cache_dir,
    )
    if seqs.n_homologues == 1:
        # Not a thin alignment but no alignment: every column holds a single
        # residue, so conservation is 1.000 everywhere by construction.
        warnings.append(
            "only 1 sequence available, so every conservation value is 1.000 "
            "by construction and the conservation term carries no information")
    elif seqs.n_homologues < 5:
        warnings.append(
            f"only {seqs.n_homologues} sequence(s) available; conservation is unreliable"
        )

    alignment = align_mod.align(
        seqs.homologues, seqs.reference.id,
        method=cfg.align_method, ebi_email=cfg.ebi_email,
    )
    cons_track = conservation.analyse(alignment, weighted=cfg.weighted_conservation)
    ref_seq = cons_track.reference_seq
    if cons_track.depth and cons_track.effective_depth:
        redundancy = cons_track.depth / cons_track.effective_depth
        if redundancy >= 1.5:
            warnings.append(
                f"homologue set is {redundancy:.1f}x redundant "
                f"({cons_track.depth} records, effective depth "
                f"{cons_track.effective_depth:.0f}); conservation is weighted accordingly"
            )

    # A homologue set assembled by an organism-level query can span serotypes
    # or subtypes. Conservation then measures how far apart those lineages are
    # rather than how variable a site is within circulating virus, and the same
    # confounding carries into any temporal comparison.
    mean_ident = float(cons_track.identity.mean()) if len(cons_track.identity) else 1.0
    if mean_ident < 0.80:
        warnings.append(
            f"mean identity to the reference is only {mean_ident:.0%}; the "
            "homologue set probably spans more than one subtype or serotype, so "
            "conservation and drift reflect lineage divergence as much as "
            "within-lineage variability"
        )

    cohorts: List[weighting_mod.Cohort] = []
    drift_track = None
    if cfg.temporal:
        try:
            columns_all = alignment.columns_on_reference()
            ids = [r.id.split()[0] for r in alignment.records]
            dates = ncbi_mod.fetch_collection_dates(
                ids, api_key=cfg.ncbi_api_key, cache_dir=cfg.cache_dir)
            # GenPept reports accessions without the version suffix.
            lookup = {k.split(".")[0]: v for k, v in dates.items()}
            years = [weighting_mod.parse_year(lookup.get(i.split(".")[0])) for i in ids]
            known = sum(1 for y in years if y)
            cohorts = weighting_mod.split_by_year(years, recent_span=cfg.recent_span)
            if not cohorts:
                warnings.append(
                    f"no temporal split ({known}/{len(years)} records carry a "
                    "collection date, or one cohort is too small)"
                )
            else:
                recent = weighting_mod.cohort_conservation(columns_all, cohorts[0])
                older = weighting_mod.cohort_conservation(columns_all, cohorts[1])
                drift_track = weighting_mod.drift(recent, older)
                smaller = min(len(cohorts[0]), len(cohorts[1]))
                if smaller < 15:
                    warnings.append(
                        f"drift estimated from cohorts of {len(cohorts[0])} and "
                        f"{len(cohorts[1])} sequences; the smaller one is thin, so "
                        "treat the drift term as indicative"
                    )
        except Exception as exc:
            warnings.append(f"temporal stratification unavailable ({exc})")

    if cfg.use_topology:
        span = antigen.surface_span
        topology = topo_mod.resolve(
            ref_seq, accession=uniprot_for(virus, antigen),
            ectodomain=span,
            allow_network=cfg.allow_topology_network,
            cache_dir=cfg.cache_dir,
            source=(f"catalogued surface span {span[0]}-{span[1]}"
                    if span else None),
        )
        if topology.source.startswith("hydropathy"):
            if topology.fallback_reason:
                # The mask decides which residues a candidate may be called
                # on, so this is a degraded run and not a lesser annotation.
                warnings.append(
                    "curated topology was asked for and could not be read "
                    f"({topology.fallback_reason}); the hydropathy heuristic "
                    "was used instead, and the candidates it yields can "
                    "differ substantially")
            else:
                warnings.append(
                    "topology from hydropathy heuristic, not curated annotation")
        elif topology.source.startswith("catalogued"):
            warnings.append(
                f"surface limited to residues {span[0]}-{span[1]} by the "
                f"catalogue; the UniProt topology of this precursor describes "
                f"the infected cell, not the particle, and leaves no "
                f"accessible residue")
    else:
        topology = topo_mod.predict(ref_seq, ectodomain=(1, len(ref_seq)))

    uniprot = uniprot_for(virus, antigen)

    key = f"{virus.key}/{antigen.gene}"
    struct_track: Optional[structure_mod.StructureTrack] = None
    homology: Optional[structure_mod.Homology] = None
    renumbering_note: Optional[str] = None
    if cfg.use_structure:
        pinned = (cfg.pdb_ids or {}).get(key)
        # A structural track is read in the numbering of the accession the
        # entry is deposited under. Where that entry annotates a different
        # isolate from the RefSeq reference, the two numberings are not the
        # same, so the alignment between them is composed with the SIFTS map
        # rather than assumed to be the identity.
        if uniprot:
            try:
                renumbering = transfer_mod.own_numbering(
                    ref_seq, uniprot, cfg.cache_dir)
            except Exception as exc:  # noqa: BLE001 - reported, not hidden
                renumbering = None
                warnings.append(
                    f"could not check that {uniprot} is numbered as the "
                    f"reference ({exc}); structural positions are taken to "
                    f"coincide with it")
            else:
                if renumbering is not None:
                    homology = renumbering
                    # The warning waits until the tier is known. A later tier
                    # replaces this map with its own, and saying "exposure is
                    # re-numbered through X" beside "exposure transferred from
                    # Y" would make one of the two sentences false.
                    renumbering_note = (
                        f"{uniprot} annotates a different isolate from "
                        f"{antigen.reference}; exposure is "
                        f"{renumbering.describe()}")
        try:
            try:
                struct_track = structure_mod.resolve(
                    uniprot, len(ref_seq), pdb_id=pinned,
                    prefer_conformation=cfg.prefer_conformation,
                    expected_chains=oligomer_for(virus, antigen),
                    cache_dir=cfg.cache_dir, homology=homology,
                )
            except structure_mod.StructureUnavailable as direct_exc:
                # Nothing is deposited under the antigen's own accession. A
                # curated relative is tried before giving up, because the
                # alternative is to score this antigen on propensity alone,
                # which benchmarks at chance.
                tpl = transfer_mod.template_for(key) if cfg.use_transfer else None
                if tpl is not None and not pinned:
                    # The entry now belongs to the relative, so the antigen's
                    # own re-numbering, if any, is not what maps it.
                    homology = transfer_mod.homology_for(
                        ref_seq, tpl.accession, cfg.cache_dir)
                    struct_track = structure_mod.resolve(
                        uniprot, len(ref_seq),
                        prefer_conformation=cfg.prefer_conformation,
                        expected_chains=oligomer_for(virus, antigen),
                        cache_dir=cfg.cache_dir, homology=homology,
                    )
                    warnings.append(
                        f"no structure for {uniprot} ({direct_exc}); exposure "
                        f"{homology.describe()}, entry "
                        f"{struct_track.record.pdb_id.upper()}"
                    )
                elif cfg.use_predicted and uniprot and not pinned:
                    # Last tier: a predicted model, tried only once both
                    # experimental tiers have failed. A prediction is
                    # evidence of a different kind, so the warning says so
                    # and the report labels the tier; the alternative here
                    # is propensity alone, which benchmarks at chance.
                    # Measured agreement with the experimental track it
                    # replaces is in docs/BENCHMARK.md.
                    homology = None
                    struct_track = predicted_mod.track(
                        uniprot, ref_seq,
                        expected_chains=oligomer_for(virus, antigen),
                        min_plddt=cfg.min_plddt,
                        cache_dir=cfg.cache_dir,
                        allow_network=cfg.allow_topology_network,
                    )
                    warnings.append(
                        f"no experimental structure for {uniprot} "
                        f"({direct_exc}); exposure is from a PREDICTED model, "
                        f"{struct_track.record.predicted}, which is a single "
                        "chain and so reports assembly interfaces as exposed")
                else:
                    raise
            if renumbering_note is not None and _renumbering_carried(
                    struct_track):
                warnings.append(renumbering_note)
            if struct_track.fraction_modelled < 0.25:
                warnings.append(
                    f"structure {struct_track.record.pdb_id.upper()} covers only "
                    f"{100.0 * struct_track.fraction_modelled:.0f}% of the reference; "
                    "accessibility falls back to propensity outside that"
                )
            rec = struct_track.record
            want = rec.expected_chains
            if want and len(rec.target_chains) < want:
                # Burial at a subunit interface is real on the virion, so an
                # entry short of the assembly reports those residues as more
                # exposed than an antibody finds them.
                warnings.append(
                    f"structure {rec.pdb_id.upper()} holds "
                    f"{len(rec.target_chains)} of the {want} chains UniProt "
                    "states for this antigen, so interfaces buried in the "
                    "assembly read as exposed"
                )
            states = set(rec.states_available) - {"unknown"}
            if (cfg.prefer_conformation
                    and rec.conformation != cfg.prefer_conformation
                    and states):
                # Only reported where PDBe actually distinguishes the states for
                # this protein. A nucleoprotein has no prefusion form, and
                # saying its structure is not prefusion is noise, not a caveat.
                warnings.append(
                    f"structure {rec.pdb_id.upper()} is "
                    f"{rec.conformation}, not {cfg.prefer_conformation}; "
                    f"entries in {' and '.join(sorted(states))} exist for this "
                    "protein and the two states present different surfaces"
                )
        except Exception as exc:
            warnings.append(f"no structure used ({_explain(exc)})")
            struct_track = None

    # Fetched once and shared by the glycan and patch steps, so the two cannot
    # disagree about which model they are describing.
    cif_text: Optional[str] = None
    predicted_geometry = (struct_track is not None
                          and struct_track.record.predicted is not None)
    if predicted_geometry:
        # The predicted model's exposure track is used; its geometry is not.
        # A glycan cone and a conformational patch are both claims about a
        # surface, and the model is one chain, so either could be centred on
        # an interface the assembled antigen buries. A one-dimensional
        # exposure value averaged over a window survives that error; a patch
        # seeded on the most exposed residue does not, because that is
        # exactly where the single-chain artefact is largest.
        warnings.append(
            "exposure is predicted, so glycan shielding is taken from "
            "sequence and no conformational patch is grown: both describe a "
            "surface, and a single-chain model does not have the assembled "
            "antigen's")
    elif struct_track is not None and uniprot:
        try:
            cif_text = structure_mod.fetch_cif(
                struct_track.record.pdb_id, cfg.cache_dir)
        except Exception as exc:
            warnings.append(f"coordinates unavailable ({exc})")

    shield: Optional[glycan_mod.GlycanShield] = None
    if cfg.use_glycan:
        # Reference-frame columns, not raw alignment rows: a gapped MSA is
        # longer than the reference, so its column i is not position i+1.
        columns = alignment.columns_on_reference()
        # Which sequons the curated entry records as glycosylated. Reported
        # per site and used in no score, so a failure here costs an
        # annotation and nothing else.
        observed = None
        if uniprot:
            try:
                observed = glycan_mod.curated_sites(
                    uniprot, ref_seq, cache_dir=cfg.cache_dir,
                    allow_network=cfg.allow_topology_network)
            except Exception as exc:
                warnings.append(
                    f"no curated glycosylation annotation for {uniprot} "
                    f"({exc}); sequons are reported as predicted")
        try:
            if cif_text is not None and uniprot:
                shield = glycan_mod.from_structure(
                    ref_seq, cif_text, uniprot, columns, homology=homology,
                    observed=observed)
            else:
                shield = glycan_mod.from_sequence(ref_seq, columns, observed)
        except Exception as exc:
            warnings.append(
                f"glycan shielding from sequence only ({_explain(exc)})")
            shield = glycan_mod.from_sequence(ref_seq, columns, observed)

    patches: Optional[patch_mod.PatchSet] = None
    if cfg.conformational:
        if predicted_geometry:
            pass  # already said why, where the model was accepted
        elif cif_text is None or struct_track is None:
            warnings.append(
                "conformational patches need solved coordinates; none were used")
        else:
            try:
                patches = patch_mod.build(
                    ref_seq, cif_text, uniprot, struct_track, cons_track,
                    shield=shield, drift=drift_track,
                    accessible=topology.accessible_mask(),
                    limit=cfg.patch_limit, homology=homology,
                )
            except Exception as exc:
                warnings.append(f"no conformational patch ({_explain(exc)})")

    profiles = bcell.profile(ref_seq, weights=cfg.bcell_weights)
    # Confine both the calling and the percentile calibration to residues that
    # could be displayed on the surface, so an inaccessible region cannot
    # out-compete the ectodomain for the threshold.
    eligible = topology.accessible_mask() if cfg.require_accessible else None
    if eligible is not None and not eligible.any():
        warnings.append("no surface-accessible residues; topology filter disabled")
        eligible = None
    regions = bcell.call_regions(
        profiles, threshold=cfg.threshold, percentile=cfg.percentile,
        min_length=cfg.min_length, max_length=cfg.max_length, merge_gap=cfg.merge_gap,
        conservation=cons_track.conservation, identity=cons_track.identity,
        eligible=eligible,
    )
    if not regions and eligible is not None:
        regions = bcell.call_whole_stretches(
            profiles, eligible, min_length=cfg.min_length, max_length=cfg.max_length,
            conservation=cons_track.conservation, identity=cons_track.identity,
        )
        if regions:
            warnings.append(
                f"no propensity peak spanned {cfg.min_length}+ accessible residues; "
                f"reporting {len(regions)} whole-ectodomain candidate(s) instead, "
                "to be judged on conservation rather than antigenicity"
            )
        else:
            warnings.append(
                f"no accessible stretch of {cfg.min_length}+ residues; no candidates"
            )

    tcell_result: Optional[tcell_mod.TCellResult] = None
    if cfg.with_tcell:
        tcell_result = tcell_mod.predict(
            ref_seq, alleles_i=cfg.alleles_i, alleles_ii=cfg.alleles_ii,
            skip_class_ii=cfg.skip_class_ii,
        )
        if not tcell_result.available:
            warnings.append(tcell_result.note or "T-cell prediction unavailable")
        elif tcell_result.note:
            warnings.append(tcell_result.note)

    epitopes = score_mod.score_epitopes(
        virus, antigen, regions, profiles, cons_track, topology, tcell_result,
        weights=cfg.weights, require_accessible=cfg.require_accessible,
        min_accessible_fraction=cfg.min_accessible_fraction,
        structure=struct_track, shield=shield, drift=drift_track,
        apply_glycan_penalty=cfg.apply_glycan_penalty,
        min_conservation=cfg.min_conservation,
    )
    n_filtered = len(regions) - len(epitopes)
    if n_filtered > 0:
        reason = "not surface-accessible"
        if cfg.min_conservation is not None:
            reason += (f" or below the {cfg.min_conservation:.0%} "
                       "conservation floor")
        warnings.append(f"{n_filtered} region(s) discarded as {reason}")

    escape_sites: Optional[escape_mod.EscapeSites] = None
    if cfg.avoid_escape and uniprot:
        escape_sites = escape_mod.fetch_sites(
            uniprot, ref_seq, cache_dir=cfg.cache_dir,
            max_fraction=cfg.max_escape_fraction)
        if escape_sites.available:
            epitopes, dropped = escape_mod.partition(epitopes, escape_sites)
            warnings.append(
                f"{len(dropped)} epitope(s) dropped by the escape filter; "
                f"{escape_sites.summary()}")
            if not epitopes:
                warnings.append(
                    "the escape filter left no candidate; every region that "
                    "survived the other filters sits on mapped escape "
                    "positions")
        else:
            warnings.append(escape_sites.summary())

    peptide_spans = [(e.peptide, e.start, e.end) for e in epitopes]

    developability = None
    if cfg.use_developability and peptide_spans:
        try:
            developability = dev_mod.screen(
                ref_seq, peptide_spans, uniprot=uniprot, cif_text=cif_text,
                modelled=struct_track.modelled if struct_track else None)
        except Exception as exc:  # noqa: BLE001 - reported, not hidden
            warnings.append(
                f"developability not screened ({_explain(exc)})")

    # Cross-reactivity with the rest of the panel is added afterwards by
    # ``run``, which is the only caller that knows what else was screened.
    selfsim = None
    if cfg.use_selfsim and peptide_spans:
        try:
            proteome = selfsim_mod.fetch_human_proteome(cfg.cache_dir)
            selfsim = selfsim_mod.screen(
                peptide_spans, proteome, uniprot=uniprot,
                shuffles=cfg.selfsim_shuffles)
        except Exception as exc:  # noqa: BLE001 - reported, not hidden
            warnings.append(
                f"self-similarity not screened ({_explain(exc)})")

    coverage = None
    if cfg.allele_frequencies and tcell_result and tcell_result.available:
        try:
            pops = pop_mod.read_frequencies(Path(cfg.allele_frequencies))
            hit_map: Dict[str, List[int]] = {}
            spans = [(e.start, e.end) for e in epitopes]
            for b in tcell_result.bindings:
                for k, (lo, hi) in enumerate(spans):
                    if b.start >= lo and b.end <= hi:
                        seen = hit_map.setdefault(b.allele, [])
                        if k not in seen:
                            seen.append(k)
            coverage = pop_mod.report(hit_map, pops)
            if coverage.note:
                warnings.append(f"population coverage: {coverage.note}")
        except Exception as exc:  # noqa: BLE001 - reported, not hidden
            warnings.append(f"population coverage unavailable ({exc})")
    elif cfg.allele_frequencies:
        warnings.append(
            "population coverage needs MHC predictions; run with --with-tcell")

    summary = score_mod.score_antigen(
        virus, antigen, epitopes, cons_track, topology,
        n_homologues=seqs.n_homologues, alignment_method=alignment.method,
        tcell_available=bool(tcell_result and tcell_result.available),
        structure=struct_track, shield=shield,
        notes="; ".join(warnings),
    )

    return AntigenRun(
        virus=virus, antigen=antigen, sequences=seqs, alignment=alignment,
        conservation=cons_track, topology=topology, profiles=profiles,
        epitopes=epitopes, summary=summary, structure=struct_track,
        escape_sites=escape_sites,
        shield=shield, patches=patches, developability=developability,
        selfsim=selfsim, coverage=coverage, cohorts=cohorts, drift=drift_track,
        tcell=tcell_result, warnings=warnings,
    )


def run(
    viruses: Sequence[Virus],
    cfg: RunConfig,
    *,
    genes: Optional[Sequence[str]] = None,
    roles: Optional[Sequence[str]] = None,
    on_progress=None,
) -> List[AntigenRun]:
    """Run the pipeline across a selection of viruses and antigens.

    ``genes`` restricts to named genes, ``roles`` to antigen roles (e.g.
    ``surface``). A failure on one antigen is reported through ``on_progress``
    and does not abort the sweep.
    """
    runs: List[AntigenRun] = []
    targets = []
    for virus in viruses:
        for antigen in virus.antigens:
            if genes and antigen.gene.lower() not in {g.lower() for g in genes}:
                continue
            if roles and antigen.role not in roles:
                continue
            targets.append((virus, antigen))

    for i, (virus, antigen) in enumerate(targets, start=1):
        if on_progress:
            on_progress("start", i, len(targets), virus, antigen, None)
        try:
            result = run_antigen(virus, antigen, cfg)
            runs.append(result)
            if on_progress:
                on_progress("done", i, len(targets), virus, antigen, result)
        except Exception as exc:
            if on_progress:
                on_progress("fail", i, len(targets), virus, antigen, exc)

    if cfg.cross_reactivity:
        add_cross_reactivity(runs)
    return runs


def add_cross_reactivity(runs: Sequence[AntigenRun]) -> int:
    """Fill in each candidate's closest match among the other antigens screened.

    Done after the sweep because it is the only step that needs the whole
    panel. The same number reads two ways and the run cannot know which is
    wanted: for a diagnostic antigen a peptide shared with a co-circulating
    relative is a false positive, and for a cross-protective vaccine it is the
    objective. It is therefore reported, never scored.
    """
    pool = {f"{r.virus.key}/{r.antigen.gene}": r.profiles.sequence
            for r in runs}
    if len(pool) < 2:
        return 0
    done = 0
    for r in runs:
        key = f"{r.virus.key}/{r.antigen.gene}"
        if r.selfsim is None:
            # Comparing the panel against itself needs no human proteome, so it
            # must not depend on the human screen having been asked for: a
            # panel run without --self-similarity still wants to know which of
            # its antigens share a peptide. An empty holder is created, with
            # the human fields left at their defaults and the proteome named as
            # not screened, so nothing reads as a measured zero.
            r.selfsim = selfsim_mod.SelfSimilarity(
                uniprot="", proteome="not screened",
                reports=[selfsim_mod.SelfReport(peptide=e.peptide,
                                                start=e.start, end=e.end)
                         for e in r.epitopes])
            if not r.selfsim.reports:
                continue
        others = {k: v for k, v in pool.items() if k != key}
        for rep in r.selfsim.reports:
            best_len, best_id, best_who = 0, 0.0, ""
            for label, seq in others.items():
                sub = selfsim_mod.parse_proteome(f">{label}\n{seq}\n", label)
                hit = selfsim_mod.longest_exact(rep.peptide, sub)
                local = selfsim_mod.best_local(rep.peptide, sub)
                if local.identity > best_id:
                    best_id, best_who = local.identity, label
                best_len = max(best_len, hit.length)
            rep.cross_length = best_len
            rep.cross_identity = best_id
            rep.cross_antigen = best_who
        done += 1
    return done
