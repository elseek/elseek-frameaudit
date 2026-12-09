# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Every feature read twice: off the bound complex and off a free structure.

A structural feature computed on an antibody-antibody complex is measured
after the event it is meant to predict. The interface is already formed, the
loops are already ordered, and the side chains are already in the rotamers the
antibody selected. A score built from such a feature can look informative
without being predictive, and the size of that effect is not a matter of
opinion: where the same protein has also been solved without an antibody, the
feature can be read off both and the two values compared.

The free structure is not a model of the apo state. It is another experiment
on the same protein in which no antibody was present, which is the state a
prospective user of the method actually has. Two states count as free, apo and
a homo-oligomer of the antigen alone, on the ground that a trimeric
glycoprotein's trimer is not a bound state; the reference's own copies are kept
in the calculation for the same reason they are kept on the bound side.

The precedent for requiring an unbound structure rather than correcting for the
bound one is the protein-protein docking benchmark, which admits a complex only
when unbound structures of its components exist (doi:10.1002/prot.22830,
doi:10.1016/j.jmb.2015.07.016).
"""
import io
import json
import math
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import benchmark, calibrate, featurise, structure    # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
BOUND = ROOT / "feat" / "antigens.jsonl"
WALK = ROOT / "full" / "accession_walk.json"
APO = ROOT / "apo" / "cif"
OUT = ROOT / "feat" / "boundfree.jsonl"
WORKERS = int(os.environ.get("BF_WORKERS", "3"))
#: Below this many shared positions an antigen's own correlation is noise.
MIN_SHARED = int(os.environ.get("BF_MIN_SHARED", "30"))


def own_copies(cif_text, chain):
    """The chains of the same entity sitting in a declared assembly with it.

    Within one entry, two chains of one entity have one sequence, so this is
    the rule the bound side uses, stated in the terms the reference file
    offers. Keeping them matters because a feature read on a lone subunit of
    an obligate oligomer describes a state that does not occur.
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    auth = d.get("_atom_site.auth_asym_id") or []
    ent = d.get("_atom_site.label_entity_id") or []
    ent_of = {}
    for a, e in zip(auth, ent):
        ent_of.setdefault(a, e)
    want = ent_of.get(chain)
    if want is None:
        return []
    groups, _ = structure.assembly_chains(cif_text)
    return sorted({c for g in groups if chain in g for c in g
                   if c != chain and ent_of.get(c) == want})


def reference_of(walked):
    """The usable candidate the walk stopped at, or None."""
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
        keep = own_copies(text, ref["chain"])
        free = featurise.chain_features(text, ref["chain"],
                                        pdb_id=ref["pdb"], keep=keep)
        frame = structure.sifts_entity_map(text).get(acc, {})
    except Exception as exc:                                   # noqa: BLE001
        return {"accession": acc, "error": f"{type(exc).__name__}: {exc}"[:140]}
    if not frame:
        return {"accession": acc, "error": "reference maps no residue"}

    # Both sides into the antigen's own UniProt numbering, which is the only
    # frame the two entries share: a reference is a different construct.
    at_free = {}
    for i, p in enumerate(free.positions):
        u = frame.get((ref["chain"], p))
        if u is not None:
            at_free.setdefault(u, i)
    shared = [(j, at_free[u]) for j, u in enumerate(rec["positions"])
              if u in at_free]
    if len(shared) < MIN_SHARED:
        return {"accession": acc, "error": f"only {len(shared)} shared"}
    bi = np.asarray([j for j, _ in shared])
    fi = np.asarray([i for _, i in shared])

    out = {"accession": acc, "pdb": rec["pdb"], "chain": rec["chain"],
           "ref_pdb": ref["pdb"], "ref_chain": ref["chain"],
           "ref_state": ref.get("state"), "ref_rank": ref.get("rank"),
           "ref_resolution": ref.get("resolution"),
           "n_shared": len(shared), "n_bound": len(rec["positions"]),
           "n_free": len(free.positions),
           "ref_siblings": keep, "siblings": rec.get("siblings") or [],
           "features": {}, "seconds": round(time.time() - start, 2)}

    for name in ("curated", "completed"):
        lab = np.asarray(rec[name], dtype=bool)[bi]
        out[f"n_pos_{name}"] = int(lab.sum())
        out[f"n_neg_{name}"] = int((~lab).sum())

    for name, values in rec["values"].items():
        if name not in free.values:
            continue
        b = np.asarray(values, dtype=float)[bi]
        f = np.asarray(free.values[name], dtype=float)[fi]
        ok = np.isfinite(b) & np.isfinite(f)
        if ok.sum() < MIN_SHARED:
            continue
        b, f = b[ok], f[ok]
        entry = {
            "n": int(ok.sum()),
            "rho": calibrate.spearman(b.tolist(), f.tolist()),
            "r": calibrate.pearson(b.tolist(), f.tolist()),
            "mean_bound": float(b.mean()), "mean_free": float(f.mean()),
            "mean_delta": float((b - f).mean()),
            "sd_bound": float(b.std(ddof=1)) if len(b) > 1 else 0.0,
        }
        for label in ("curated", "completed"):
            lab = np.asarray(rec[label], dtype=bool)[bi][ok]
            if 1 <= lab.sum() <= len(lab) - 1:
                entry[f"auc_bound_{label}"] = benchmark.roc_auc(b, lab)
                entry[f"auc_free_{label}"] = benchmark.roc_auc(f, lab)
        out["features"][name] = entry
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
    print(f"antigens built {len(rows)}   with a free reference {len(jobs)}"
          f"   {len(jobs)/max(len(rows),1):.1%}", flush=True)

    done = set()
    if OUT.exists():
        for line in OUT.open():
            try:
                done.add(json.loads(line)["accession"])
            except Exception:                                  # noqa: BLE001
                pass
    jobs = [j for j in jobs if j[0] not in done]
    print(f"to compare {len(jobs)}  already done {len(done)}", flush=True)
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
