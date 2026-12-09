# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Arm by difficulty by partner state, over the benchmark's unbound structures.

Reported before any bound/unbound comparison is made, because the comparison
measures something different in each stratum: a reference that was itself
lifted out of a complex with a third protein already carries part of the
imprint the comparison is meant to detect.

The unit is a side of a case, not an entry. One entry can serve several cases
and is classified once, but it enters the table once per side it serves,
because that is the unit the measurement will average over.
"""
import argparse
import csv
import json
from collections import Counter, defaultdict

STATES = ("apo", "homo_oligomer", "hetero", "antibody", "error")
DIFFICULTY = ("Rigid-body", "Medium Difficulty", "Difficult")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("components")
    ap.add_argument("states", help="classify.py output, one JSON per line")
    ap.add_argument("--table", default="", help="the benchmark page's table, "
                    "for its own multimer annotation")
    args = ap.parse_args()

    verdict = {}
    for line in open(args.states):
        if not line.strip():
            continue
        r = json.loads(line)
        verdict[(r["unbound_pdb"], r["unbound_chains"])] = r

    created = {}
    if args.table:
        for r in json.load(open(args.table)):
            if r.get("multimer"):
                created[r["case"]] = r["multimer"]

    with open(args.components) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    missing = 0
    for r in rows:
        v = verdict.get((r["unbound_pdb"], r["unbound_chains"]))
        if v is None:
            missing += 1
            r["state"] = "unclassified"
            r["resolved_by"] = ""
        else:
            r["state"] = v["state"]
            r["resolved_by"] = v["resolved_by"]
    if missing:
        print(f"components with no verdict: {missing}")

    def block(title, subset, key):
        print(f"\n=== {title} ===")
        counts = defaultdict(Counter)
        for r in subset:
            counts[key(r)][r["state"]] += 1
        used = [s for s in STATES
                if any(counts[k][s] for k in counts)]
        head = "  " + f"{'':22}" + "".join(f"{s:>16}" for s in used) + \
            f"{'total':>8}"
        print(head)
        for k in sorted(counts, key=lambda x: (DIFFICULTY.index(x)
                                               if x in DIFFICULTY else 99, x)):
            n = sum(counts[k].values())
            line = "  " + f"{k:22}" + "".join(
                f"{counts[k][s]:>16}" for s in used) + f"{n:>8}"
            print(line)
        tot = Counter()
        for k in counts:
            tot += counts[k]
        print("  " + f"{'all':22}" + "".join(f"{tot[s]:>16}" for s in used)
              + f"{sum(tot.values()):>8}")

    print("Docking Benchmark 5.5, unbound structures classified by what is "
          "bound to them")
    print(f"sides {len(rows)}; distinct entry-and-chain pairs classified "
          f"{len(verdict)}")

    block("every side, by arm", rows, lambda r: r["arm"])
    for arm in ("main", "antibody"):
        block(f"{arm} arm, by difficulty",
              [r for r in rows if r["arm"] == arm],
              lambda r: r["difficulty"])
    block("main arm, by side", [r for r in rows if r["arm"] == "main"],
          lambda r: r["side"])
    block("every side, by benchmark category", rows, lambda r: r["category"])

    print("\n=== cases where both sides are apo ===")
    sides = defaultdict(dict)
    for r in rows:
        sides[r["case"]][r["side"]] = r
    for arm in ("main", "antibody"):
        cases = [c for c, d in sides.items()
                 if next(iter(d.values()))["arm"] == arm]
        both = [c for c in cases
                if all(s["state"] == "apo" for s in sides[c].values())]
        clean = [c for c in cases
                 if all(s["state"] in ("apo", "homo_oligomer")
                        for s in sides[c].values())]
        any_bound = [c for c in cases
                     if any(s["state"] in ("hetero", "antibody")
                            for s in sides[c].values())]
        print(f"  {arm:9} cases {len(cases):4}   both apo {len(both):4} "
              f"({100.0 * len(both) / len(cases):.1f}%)   "
              f"both antibody-free {len(clean):4}   "
              f"a side bound to another protein {len(any_bound):4}")

    print("\n=== how the component was resolved ===")
    for k, n in sorted(Counter(r["resolved_by"] for r in rows).items(),
                       key=lambda kv: -kv[1]):
        print(f"  {k or '(none)':28} {n:4}")

    print("\n=== sides whose unbound coordinates the benchmark built "
          "itself ===")
    if created:
        for case, note in sorted(created.items()):
            states = "/".join(f"{s}:{sides[case][s]['state']}"
                              for s in sorted(sides.get(case, {})))
            arm = next(iter(sides[case].values()))["arm"]
            print(f"  {case:14} {arm:9} {note:34} {states}")
        print(f"  {len(created)} cases. The deposited entry is a monomer and "
              f"the benchmark's unbound file is an")
        print("  oligomer it generated, so the verdict below describes the "
              "deposit, not that file.")
    else:
        print("  (the benchmark's own annotation was not supplied)")

    print("\n=== entries not retrievable ===")
    bad = [(k, v) for k, v in verdict.items() if v["state"] == "error"]
    for (pdb, ch), v in sorted(bad):
        print(f"  {pdb}_{ch or '-'}  {v['error'][:70]}")
    print(f"  {len(bad)} of {len(verdict)}")


if __name__ == "__main__":
    main()
