# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""What state the benchmark's unbound reference entries are in.

Two of them PDBe no longer serves at all, which is how this started. The
question that followed is how many of the rest have been withdrawn, replaced
or re-refined since the benchmark was built, because a reference structure is
only a reference if it is still the structure the benchmark says it is.

For an entry PDB marks obsolete, the successor is compared against the
coordinates the benchmark actually distributes, by the test in
`replacements.py`: sequence, residue numbering, and CA B-factors, which a
rigid-body superposition does not change. A successor with the same sequence
and different B-factors is different data, and substituting it would make the
comparison measure the change of refinement rather than the change of binding
state.

Resumable: one JSON record per line, appended, so a run cut short by the
network continues from what is on disk.
"""
import argparse
import csv
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import http, structure                            # noqa: E402
from replacements import cif_ca, compare, pdb_ca                # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
STATUS = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/status/"
BATCH = 100


def statuses(ids):
    """PDB status of many entries, asked in batches rather than one by one."""
    out = {}
    ids = list(ids)
    for i in range(0, len(ids), BATCH):
        chunk = [x.lower() for x in ids[i:i + BATCH]]
        # The form content type is required: without it the endpoint answers
        # 422 even for a single identifier.
        resp = http.request(
            "POST", STATUS, data=",".join(chunk), timeout=120,
            headers={"Content-Type": "application/x-www-form-urlencoded"})
        out.update(resp.json())
        print(f"  status {min(i + BATCH, len(ids))}/{len(ids)}",
              file=sys.stderr, flush=True)
        time.sleep(0.2)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("components")
    ap.add_argument("out")
    ap.add_argument("--structures",
                    default=str(ROOT / "db5" / "structures"))
    ap.add_argument("--cache", default=str(ROOT / "db5" / "cif"))
    args = ap.parse_args()

    with open(args.components) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    # One record per entry; the case and side are kept so that an obsolete
    # entry can be compared against the file the benchmark ships for it.
    users = {}
    for r in rows:
        users.setdefault(r["unbound_pdb"], []).append(r)

    out = Path(args.out)
    done = {}
    if out.exists():
        for line in out.read_text().splitlines():
            if line.strip():
                rec = json.loads(line)
                done[rec["pdb"]] = rec

    todo = [p for p in sorted(users) if p not in done]
    print(f"{len(users)} entries, {len(done)} on disk, {len(todo)} to ask",
          file=sys.stderr)
    state = statuses(todo) if todo else {}

    fh = out.open("a")
    for n, pdb in enumerate(todo, 1):
        recs = state.get(pdb.lower()) or []
        info = recs[0] if recs else {}
        succ = [s.upper() for s in (info.get("superceded_by") or [])]
        rec = {"pdb": pdb, "status": info.get("status_code", "UNKNOWN"),
               "since": info.get("since", ""),
               "method": info.get("experimental_method_class", ""),
               "superseded_by": succ, "sides": len(users[pdb]),
               "cases": sorted({r["case"] for r in users[pdb]}),
               "comparison": None, "error": ""}

        if rec["status"] == "OBS" and succ:
            use = users[pdb][0]
            side = "r" if use["side"] == "receptor" else "l"
            name = f"{use['bound_pdb']}_{side}_u.pdb"
            path = Path(args.structures) / name
            try:
                dist = pdb_ca(path, "A")
                if not dist:
                    # The distributed file keeps the entry's own chain letters
                    # where the table names them, so try those too.
                    for ch in use["unbound_chains"] or "A":
                        dist = pdb_ca(path, ch)
                        if dist:
                            break
                cif = structure.fetch_cif(succ[0], args.cache,
                                          require_sifts=False)
                best = None
                for ch in sorted({c for c in (use["unbound_chains"] or "A")}
                                 | {"A"}):
                    rep = cif_ca(cif, ch)
                    if not rep:
                        continue
                    c = compare(dist, rep)
                    c["chain"] = ch
                    if best is None or c["bfactor_share"] > \
                            best["bfactor_share"]:
                        best = c
                rec["comparison"] = best
                rec["file"] = name
            except Exception as exc:
                rec["error"] = f"{type(exc).__name__}: {exc}"
        fh.write(json.dumps(rec) + "\n")
        fh.flush()
        print(f"{n}/{len(todo)} {pdb} {rec['status']}"
              + (f" -> {','.join(succ)}" if succ else ""),
              file=sys.stderr, flush=True)
    fh.close()

    # Re-read, so the summary covers what is on disk rather than only what
    # this run added.
    records = [json.loads(line) for line in out.read_text().splitlines()
               if line.strip()]

    obs = [r for r in records if r["status"] == "OBS"]
    withsucc = [r for r in obs if r["superseded_by"]]
    same = [r for r in withsucc
            if (r.get("comparison") or {}).get("same_refinement")]
    print()
    print("state of the benchmark's unbound reference entries")
    print(f"  entries {len(records)}")
    from collections import Counter

    for code, n in sorted(Counter(r["status"] for r in records).items()):
        print(f"    {code:8} {n}")
    print(f"  obsolete {len(obs)}; of those with a named successor "
          f"{len(withsucc)}; of those the same refinement {len(same)}")
    if withsucc:
        print()
        print("  obsolete entries, successor against the distributed file")
        print(f"    {'entry':7}{'successor':11}{'sides':>6}"
              f"{'numbers':>9}{'same aa':>9}{'B equal':>9}"
              f"{'median dB':>11}  same refinement")
        for r in sorted(withsucc, key=lambda r: r["pdb"]):
            c = r.get("comparison") or {}
            if not c:
                print(f"    {r['pdb']:7}{','.join(r['superseded_by']):11}"
                      f"{r['sides']:>6}   not compared: {r['error'][:40]}")
                continue
            print(f"    {r['pdb']:7}{','.join(r['superseded_by']):11}"
                  f"{r['sides']:>6}"
                  f"{c['shared_numbers']:>5}/{c['n_distributed']:<3}"
                  f"{c['same_residue_type']:>9}"
                  f"{100 * c['bfactor_share']:>8.1f}%"
                  f"{c['bfactor_median_diff']:>11.2f}"
                  f"  {'yes' if c['same_refinement'] else 'no'}")


if __name__ == "__main__":
    main()
