# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Per-residue bound and free values on the shared positions, kept.

boundfree.py wrote one summary row per antigen, which answers whether a
feature means the same thing without the antibody but cannot answer what the
feature does once exposure is controlled for: a conditional AUC within RSA
deciles, a partial rank correlation and an out-of-sample incremental AUC all
need the residues, not their summary.

So this writes the residues. The reference coordinates are a 9 GB cache that
does not outlive the container; the shared-position values are a few
megabytes and are the only part that cannot be recomputed without downloading
the references again, so they are written in a form the repository can hold
and every later statistic is derived from them.

Both sides are on the antigen's own UniProt numbering, the only frame a
complex and a different construct of the same protein share, and both are
restricted to the positions both model. The labels come from the bound side
and do not move: only the coordinates change.
"""
import io
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import featurise, structure                     # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
BOUND = ROOT / "feat" / "antigens.jsonl"
WALK = ROOT / "full" / "accession_walk.json"
APO = ROOT / "apo" / "cif"
OUT = ROOT / "feat" / "freestrat.jsonl"
WORKERS = int(os.environ.get("FS_WORKERS", "2"))
MIN_SHARED = int(os.environ.get("FS_MIN_SHARED", "30"))

#: Only the columns a controlled comparison needs. RSA is the control, the
#: displacement parameter is the feature under test, and the raw B is kept
#: beside its standardised form because only the standardised one is
#: comparable between entries and a reader should be able to see both.
COLUMNS = ("rsa", "bfactor_z", "bfactor")


def own_copies(cif_text, chain):
    """The chains of the same entity sitting in a declared assembly with it."""
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    auth = d.get("_atom_site.auth_asym_id") or []
    ent = d.get("_atom_site.label_entity_id") or []
    ent_of = {}
    for a, e in zip(auth, ent):
        ent_of.setdefault(a, e)
    want = ent_of.get(chain)
    if want is None:
        return [], method_of(d)
    groups, _ = structure.assembly_chains(cif_text)
    return sorted({c for g in groups if chain in g for c in g
                   if c != chain and ent_of.get(c) == want}), method_of(d)


def method_of(d):
    """The reference's experimental method.

    Needed because the displacement parameter of a reconstruction is not a
    crystallographic temperature factor. A free reading taken from an EM
    reference is a reading of a different quantity, so the method travels
    with the row and the diffraction-only subset can be taken later.
    """
    m = d.get("_exptl.method") or []
    if isinstance(m, str):
        return m
    return m[0] if m else "?"


def reference_of(walked):
    if not walked or not walked.get("rank"):
        return None
    for step in reversed(walked.get("trail") or []):
        if step.get("chain") and step.get("state") in ("apo", "homo_oligomer"):
            return step
    return None


def one(job):
    acc, rec, ref = job
    start = time.time()
    path = APO / f"{ref['pdb']}_updated.cif"
    if not path.exists():
        return {"accession": acc, "error": "reference not cached"}
    try:
        text = path.read_text()
        keep, method = own_copies(text, ref["chain"])
        free = featurise.chain_features(text, ref["chain"],
                                        pdb_id=ref["pdb"], keep=keep)
        frame = structure.sifts_entity_map(text).get(acc, {})
    except Exception as exc:                                   # noqa: BLE001
        return {"accession": acc, "error": f"{type(exc).__name__}: {exc}"[:140]}
    if not frame:
        return {"accession": acc, "error": "reference maps no residue"}

    at_free = {}
    for i, p in enumerate(free.positions):
        u = frame.get((ref["chain"], p))
        if u is not None:
            at_free.setdefault(u, i)
    shared = [(j, at_free[u], u) for j, u in enumerate(rec["positions"])
              if u in at_free]
    if len(shared) < MIN_SHARED:
        return {"accession": acc, "error": f"only {len(shared)} shared"}
    bi = np.asarray([j for j, _, _ in shared])
    fi = np.asarray([i for _, i, _ in shared])

    out = {"accession": acc, "pdb": rec["pdb"], "chain": rec["chain"],
           "method": rec.get("method"), "resolution": rec.get("resolution"),
           "ref_pdb": ref["pdb"], "ref_chain": ref["chain"],
           "ref_state": ref.get("state"), "ref_rank": ref.get("rank"),
           "ref_resolution": ref.get("resolution"), "ref_method": method,
           "ref_siblings": keep, "siblings": rec.get("siblings") or [],
           "n_shared": len(shared),
           "positions": [int(u) for _, _, u in shared],
           "curated": [bool(v) for v in
                       np.asarray(rec["curated"], dtype=bool)[bi]],
           "completed": [bool(v) for v in
                         np.asarray(rec["completed"], dtype=bool)[bi]],
           "bound": {}, "free": {},
           "seconds": round(time.time() - start, 2)}

    def rounded(a, nd):
        return [None if not np.isfinite(v) else round(float(v), nd) for v in a]

    for name in COLUMNS:
        if name not in rec["values"] or name not in free.values:
            continue
        nd = 4 if name != "bfactor" else 2
        out["bound"][name] = rounded(
            np.asarray(rec["values"][name], dtype=float)[bi], nd)
        out["free"][name] = rounded(
            np.asarray(free.values[name], dtype=float)[fi], nd)
    return out


def main():
    rows = {}
    for line in BOUND.open():
        d = json.loads(line)
        if "error" not in d:
            rows[d["accession"]] = d
    walked = json.loads(WALK.read_text())
    jobs = []
    for acc, rec in rows.items():
        ref = reference_of(walked.get(acc))
        if ref:
            jobs.append((acc, rec, ref))
    print(f"antigens built {len(rows)}   with a free reference {len(jobs)}",
          flush=True)
    done = set()
    if OUT.exists():
        for line in OUT.open():
            try:
                done.add(json.loads(line)["accession"])
            except Exception:                                  # noqa: BLE001
                pass
    jobs = [j for j in jobs if j[0] not in done]
    print(f"to write {len(jobs)}  already done {len(done)}", flush=True)
    t0 = time.time()
    with OUT.open("a") as fh, Pool(WORKERS) as pool:
        for i, rec in enumerate(pool.imap_unordered(one, jobs, chunksize=1), 1):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            if i % 25 == 0:
                el = time.time() - t0
                print(f"  {i}/{len(jobs)}  {el/60:.1f} min"
                      f"  eta {(len(jobs)-i)*el/i/60:.0f} min", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
