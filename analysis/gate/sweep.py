# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""What the published surface gate excludes, as a function of where it is set.

The published definition labels a residue only if its free RSA clears a gate
(0.10 in doi:10.1093/bib/bbac567 Methods 2.3) before the burial test is
applied, so a residue the antibody demonstrably touches is dropped when it is
not exposed enough on the isolated chain.

This script has never been run. It is written and it is unrunnable here: it
reads `full/entries.jsonl`, which `full/build.py` builds from
`bench/funnel_entries.json`, a file no committed script in this repository
writes. An earlier version of this docstring asserted how many contact
residues the gate drops over the whole set. That figure came from no
committed output and is gone, along with the write-up it supported in
`docs/feature_survey.md`; `analysis/README.md` records what the arm needs.

What it would do, once the input exists: recompute the free RSA of every
contact residue and walk the gate from 0.05 to 0.25. A single drop rate
cannot say whether the gate's value is wrong or whether a gate is the wrong
device, which is the question the walk exists to separate.

Each residue also carries what it is and how concave its surroundings are
(CX, doi:10.1093/bioinformatics/18.7.980), because the two candidate
explanations differ in what the dropped residues should look like: a
thresholding artefact puts them just under the line, a device failure puts
them in clefts whose free RSA no gate value recovers.
"""
import json
import os
import random
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import benchset, structure                          # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
CIF = ROOT / "bench" / "cif"
OUT = ROOT / "gate" / "contacts.jsonl"
WORKERS = int(os.environ.get("GATE_WORKERS", "2"))
SAMPLE = int(os.environ.get("GATE_SAMPLE", "600"))


def jobs():
    out = []
    for line in (ROOT / "full" / "entries.jsonl").open():
        r = json.loads(line)
        if "error" in r:
            continue
        want = []
        for a in r.get("antigens") or []:
            if not a.get("passes") or not a.get("ab") or not a.get("contact"):
                continue
            want.append({"chain": a["chain"], "ab": list(a["ab"]),
                         "contact": list(a["contact"]),
                         "surface": list(a["surface"])})
        if want:
            out.append((r["pdb"], want))
    return out


def clean_model(chains):
    from Bio.PDB.Model import Model

    model = Model(0)
    for chain in chains:
        copy = chain.copy()
        for res in [x for x in copy
                    if x.get_resname() not in benchset.THREE_TO_ONE]:
            copy.detach_child(res.id)
        for res in copy:
            for atom in [a for a in res if a.element in ("H", "D")]:
                res.detach_child(atom.id)
        model.add(copy)
    return model


def one(job):
    pdb, want = job
    path = CIF / f"{pdb}_updated.cif"
    if not path.exists():
        return []
    try:
        text = path.read_text()
        from Bio.PDB.MMCIFParser import MMCIFParser
        import io as _io
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            st = MMCIFParser(QUIET=True).get_structure(pdb, _io.StringIO(text))
        model = next(iter(st))
        chains = {c.id: c for c in model}
        positions = benchset.entity_positions(text)
    except Exception as exc:                                   # noqa: BLE001
        return [{"pdb": pdb, "error": f"{type(exc).__name__}: {exc}"[:120]}]

    rows = []
    for w in want:
        cid = w["chain"]
        if cid not in chains or any(c not in chains for c in w["ab"]):
            continue
        index = positions.get(cid) or {}
        try:
            free_model = clean_model([chains[cid]])
            from Bio.PDB.SASA import ShrakeRupley
            ShrakeRupley(probe_radius=benchset.PROBE_RADIUS,
                         n_points=benchset.SASA_POINTS).compute(
                free_model, level="R")
            free = {res.id: float(res.sasa) for res in next(iter(free_model))}
            bound = benchset._residue_sasa(
                [chains[cid]] + [chains[c] for c in w["ab"]])
            # CX on the isolated chain, from the same cleaned coordinates the
            # free area came from, so the two describe one object.
            coords, groups, keys = [], [], []
            n = 0
            for res in next(iter(free_model)):
                idx = []
                for atom in res:
                    coords.append(atom.coord)
                    idx.append(n)
                    n += 1
                if idx:
                    groups.append(np.asarray(idx))
                    keys.append(res.id)
            cx = (structure._cx_index(np.asarray(coords, dtype=float), groups)
                  if coords else np.zeros(0))
            cx_by = dict(zip(keys, cx.tolist()))
        except Exception as exc:                               # noqa: BLE001
            rows.append({"pdb": pdb, "chain": cid,
                         "error": f"{type(exc).__name__}: {exc}"[:120]})
            continue

        contact = set(w["contact"])
        out = []
        for res in chains[cid]:
            one_letter = benchset.THREE_TO_ONE.get(res.get_resname())
            if one_letter is None:
                continue
            pos = index.get((res.id[1], res.id[2]))
            if pos is None or pos not in contact:
                continue
            a_free = free.get(res.id)
            a_bound = bound.get((cid, res.id))
            if a_free is None or a_bound is None:
                continue
            mx = benchset.MAX_ASA[one_letter]
            out.append([pos, one_letter,
                        round(a_free / mx, 5),
                        round((a_free - a_bound) / mx, 5),
                        round(cx_by.get(res.id, float("nan")), 4)])
        rows.append({"pdb": pdb, "chain": cid, "n_contact": len(contact),
                     "n_read": len(out), "rows": out})
    return rows


def main():
    todo = jobs()
    # Shuffled, not sorted, and with a fixed seed. The run is long enough that
    # it may be read before it ends, and in entry order the part that is
    # finished would be an alphabetical slice of the Protein Data Bank rather
    # than a sample of it; shuffled, any prefix is an unbiased sample of the
    # whole and the figure can be quoted with its coverage.
    random.Random(20260102).shuffle(todo)
    if SAMPLE and SAMPLE < len(todo):
        todo = todo[:SAMPLE]
    done = set()
    if OUT.exists():
        for line in OUT.open():
            try:
                d = json.loads(line)
                done.add(d.get("pdb"))
            except Exception:                                  # noqa: BLE001
                pass
    todo = [j for j in todo if j[0] not in done]
    print(f"entries to read {len(todo)}   workers {WORKERS}", flush=True)
    t0 = time.time()
    with OUT.open("a") as fh, Pool(WORKERS) as pool:
        for i, rows in enumerate(pool.imap_unordered(one, todo, chunksize=1), 1):
            for rec in rows:
                fh.write(json.dumps(rec) + "\n")
            fh.flush()
            if i % 50 == 0:
                el = time.time() - t0
                print(f"  {i}/{len(todo)}  {el/60:.1f} min  "
                      f"eta {(len(todo)-i)*el/i/60:.0f} min", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
