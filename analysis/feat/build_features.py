# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Assemble one feature table and two label sets per antigen.

An antigen here is a UniProt accession, not a chain of an entry: SARS-CoV-2
spike is one antigen with 686 antibody-bound chains across 202 constructs, and
counting it 686 times would make the averages a statement about how often it
has been crystallised. Footprints are merged in the frame the depositor
declared, which survives the deletions and substitutions that make two
constructs two sequences.

Two label sets come out of the same pass. The curated set is the footprint of
the one representative entry, which is what a benchmark built on single entries
sees. The completed set is the union over every entry of that antigen, which is
what the antigen is actually known to present. The difference between the two
is the measurement the 2x2 design is for.

Features are read from the representative entry only, with the antibody gone
and the antigen's own copies within the declared assembly kept.
"""
import json
import os
import sys
import time
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np

from episieve import featurise, structure

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
CIF = ROOT / "bench" / "cif"
OUT = ROOT / "feat"
WORKERS = int(os.environ.get("FEAT_WORKERS", "4"))
#: Below this many labelled residues an antigen's own AUC is not a measurement.
MIN_POSITIVE = int(os.environ.get("FEAT_MIN_POSITIVE", "5"))
MIN_NEGATIVE = int(os.environ.get("FEAT_MIN_NEGATIVE", "20"))


def load():
    rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
    return [r for r in rows if "error" not in r]


def resolution(meta, pdb):
    row = meta.get(pdb, {})
    for key in ("res_refine", "res_reflns", "res_em"):
        value = row.get(key)
        if value not in (None, "", ".", "?"):
            try:
                return float(value)
            except ValueError:
                pass
    return 99.0


def entry_records(row):
    """The antigen records of one entry, already in the shared frame.

    One entry is one unit of work because one entry is one parse of the
    coordinate table, and that parse is the whole cost: the frame and the
    identity both come out of it, and the records that come back are small.
    Holding every entry's frame in one process, as the first draft did, meant
    carrying tens of millions of residue mappings for the sake of translating
    a few thousand footprints.
    """
    pdb = row["pdb"]
    path = CIF / f"{pdb}_updated.cif"
    if not path.exists():
        return [], 0
    try:
        text = path.read_text()
        frame = structure.sifts_entity_map(text)
        accs, moved = structure.resolved_accessions(text, frame=frame)
    except Exception:                                          # noqa: BLE001
        return [], 0
    asm = [set(s) for s in (row.get("assemblies") or [])]
    ags = row["ags"]
    seqs = {a["chain"]: a.get("seq") for a in ags}
    out = []
    for a in ags:
        chain = a["chain"]
        for acc in accs.get(chain) or ():
            table = frame.get(acc)
            if not table:
                # SIFTS maps the chain to nothing and the declared accession
                # survived; there is no frame, so the chain cannot join a
                # merged label set and is counted as such.
                continue

            def up(ps, table=table, chain=chain):
                return sorted({table[(chain, p)] for p in ps
                               if (chain, p) in table})

            sibs = sorted({c for s in asm if chain in s for c in s
                           if c != chain and seqs.get(c)
                           and seqs[c] == a.get("seq")})
            out.append((acc, {
                "pdb": pdb, "chain": chain,
                "res": row["res"], "method": row["method"],
                "siblings": sibs,
                # A count, as the build records it: the frames of two
                # constructs differ, so the number of modelled residues is
                # the comparable measure of how much of the antigen an entry
                # shows.
                "modelled": int(a.get("modelled") or 0),
                "surface": up(a.get("surface") or []),
                "contact": up(a.get("contact") or []),
                "buried": up(a.get("buried") or []),
            }))
    return out, len(moved)


def collect(rows, meta):
    """accession -> list of chain records, each already in the shared frame."""
    jobs = []
    for r in rows:
        ags = [a for a in (r.get("antigens") or []) if a.get("passes")]
        if not ags:
            continue
        # Only what the worker needs, so the entry's coordinates are never
        # pickled: the antigen records, the assemblies and the two metadata
        # fields the record carries.
        jobs.append({"pdb": r["pdb"], "ags": ags,
                     "assemblies": r.get("assemblies") or [],
                     "res": resolution(meta, r["pdb"]),
                     "method": (meta.get(r["pdb"], {}).get("method") or "?")})

    by_acc = defaultdict(list)
    substitutions = 0
    t0 = time.time()
    with Pool(WORKERS) as pool:
        for i, (recs, moved) in enumerate(
                pool.imap_unordered(entry_records, jobs, chunksize=8), 1):
            substitutions += moved
            for acc, rec in recs:
                by_acc[acc].append(rec)
            if i % 500 == 0:
                el = time.time() - t0
                print(f"  frames {i}/{len(jobs)}  {el/60:.1f} min"
                      f"  eta {(len(jobs)-i)*el/i/60:.0f} min", flush=True)
    print(f"  chains whose accession SIFTS substituted: {substitutions}",
          flush=True)
    return by_acc


def one(job):
    """Build the table for one antigen. Returns a record or an error."""
    acc, records = job
    start = time.time()
    # The representative is the entry that shows the most of the antigen at the
    # best resolution: coverage first, because a feature cannot be scored at a
    # position that is not modelled, and resolution to break the tie.
    best = max(records, key=lambda d: (d["modelled"], -d["res"]))
    path = CIF / f"{best['pdb']}_updated.cif"
    # Twice: once on the particle the depositor declared and once on the
    # isolated chain. The particle is the primary, because for a trimeric
    # glycoprotein the monomer does not occur, but the two masks are not the
    # same set: of the 209159 residues the representative mask holds, 4217
    # are not in the particle mask, and the labelled residues inside the mask
    # go from 28551 to 28404 with the choice (analysis/feat/cells.txt, "what
    # the four masks disagree about"). The stratified cells of the design turn
    # on this choice and it cannot be fixed silently, so both are carried and
    # the sensitivity is a lookup rather than a rerun. An earlier version of
    # this comment put the mask movement at 18.6% and the label movement at
    # 2.6%, neither of which the committed measurement supports.
    try:
        text = path.read_text()
        feats = featurise.chain_features(text, best["chain"],
                                         pdb_id=best["pdb"],
                                         keep=best["siblings"])
        alone = (featurise.chain_features(text, best["chain"],
                                          pdb_id=best["pdb"], keep=())
                 if best["siblings"] else feats)
    except Exception as exc:                               # noqa: BLE001
        return {"accession": acc, "error": f"{type(exc).__name__}: {exc}"}

    frame = structure.sifts_entity_map(path.read_text()).get(acc, {})
    pos = []
    idx = []
    for i, p in enumerate(feats.positions):
        u = frame.get((best["chain"], p))
        if u is not None:
            pos.append(u)
            idx.append(i)
    if not pos:
        return {"accession": acc, "error": "representative maps no residue"}
    order = np.argsort(pos)
    pos = [pos[i] for i in order]
    idx = [idx[i] for i in order]

    values = {k: [float(v[i]) for i in idx] for k, v in feats.values.items()}
    at = {p: i for i, p in enumerate(pos)}

    # The isolated-chain values are keyed by the same entity positions, so they
    # are read back through the position map rather than by index: a chain can
    # be modelled identically either way but the lists are built separately.
    alone_at = {p: i for i, p in enumerate(alone.positions)}
    alone_values = {}
    for name, arr in alone.values.items():
        row = []
        for i in idx:
            j = alone_at.get(feats.positions[i])
            row.append(float(arr[j]) if j is not None else float("nan"))
        alone_values[name] = row

    def mask(keys):
        out = np.zeros(len(pos), dtype=bool)
        for p in keys:
            if p in at:
                out[at[p]] = True
        return out

    curated = mask(set(best["contact"]) | set(best["buried"]))
    completed = mask({p for d in records
                      for p in set(d["contact"]) | set(d["buried"])})
    # Published-definition masks, as the footprint reader computed them on the
    # isolated chain, and the same thing recomputed on the declared particle.
    surface_rep = mask(best["surface"])
    surface_any = mask({p for d in records for p in d["surface"]})
    import numpy as _np
    particle_rsa = _np.asarray(values["rsa"], dtype=float)
    surface_particle = (particle_rsa >= 0.10) & surface_rep
    surface_particle_only = particle_rsa >= 0.10

    return {
        "accession": acc,
        "pdb": best["pdb"], "chain": best["chain"],
        "method": best["method"], "resolution": best["res"],
        "siblings": best["siblings"],
        "entries": sorted({d["pdb"] for d in records}),
        "n_chain_records": len(records),
        "positions": pos,
        "residues": "".join(feats.residues[i] for i in idx),
        "values": values,
        "values_isolated": alone_values,
        "curated": curated.tolist(),
        "completed": completed.tolist(),
        "surface_rep": surface_rep.tolist(),
        "surface_any": surface_any.tolist(),
        "surface_particle": surface_particle.tolist(),
        "surface_particle_only": surface_particle_only.tolist(),
        "seconds": round(time.time() - start, 2),
    }


def main():
    meta = json.loads((ROOT / "full" / "method.json").read_text())
    rows = load()
    by_acc = collect(rows, meta)
    print(f"entries {len(rows)}   antigens {len(by_acc)}", flush=True)

    jobs = sorted(by_acc.items(), key=lambda kv: -len(kv[1]))
    out = OUT / "antigens.jsonl"
    done = set()
    if out.exists():
        for line in out.open():
            try:
                done.add(json.loads(line)["accession"])
            except Exception:                              # noqa: BLE001
                pass
    jobs = [j for j in jobs if j[0] not in done]
    print(f"to build {len(jobs)}   already built {len(done)}", flush=True)

    with out.open("a") as fh, Pool(WORKERS) as pool:
        for i, rec in enumerate(pool.imap_unordered(one, jobs, chunksize=1), 1):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            if i % 25 == 0 or "error" in rec:
                tag = rec.get("error", f"{len(rec.get('positions') or [])} res")
                print(f"  {i}/{len(jobs)}  {rec['accession']}  {tag}",
                      flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
