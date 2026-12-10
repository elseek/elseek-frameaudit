# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The cases whose unbound coordinates the benchmark built, on their own.

`docs/db5_design.md` excludes them from the main analysis in advance and asks
for them as their own set: the deposited entry is a monomer and the unbound
file is an oligomer the benchmark assembled from it, so those coordinates are
partly a model and a difference read against them is not the difference the
measurement is about. Sixteen cases carry the note, ten in the main arm and
six in the antibody arm.

The main arm's line is already in `db5_tables.txt`. What is here that is not
there: the antibody arm's generated cases, the two arms together, and the
per-case values, so that a reader can see how few cases each interval rests
on and which case supplies which value.

No test statistic is reported. Sixteen cases split two ways cannot support
one, and the design puts the effect size first in any event. The estimate and
its cluster-robust interval come from `score.py`'s own `compare`, which means
`cluster_mean` clustered on the case, so a figure here is on the same footing
as the figure it is a sensitivity analysis of.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE))

import score                                                   # noqa: E402

INCREMENTS = HERE / "db5_increments.tsv.gz"
FEATURE = "bfactor_z"


def main():
    rows = score.read_table(INCREMENTS)
    index = score.by(rows)
    bound, free = score.PAIRS[0]

    print("Docking Benchmark 5.5: the generated-assembly cases on their own")
    print(f"feature {FEATURE}   reading {bound} against {free}")
    print("the stratum filter of the main analysis changes nothing here: "
          "every generated side falls in a known stratum")
    print("no p-value by design; the estimate and its cluster-robust interval "
          "only")
    print()

    arms = (("main arm", "main"), ("antibody arm", "antibody"),
            ("both arms together", None))
    print(f"  {'subset':22} {'cases':>5} {'sides':>5} {'residues':>9} "
          f"{'bound':>9} {'free':>9} {'drop':>9}   {'95% CI of drop':>22}")
    for label, arm in arms:
        r = score.compare(index, FEATURE, score.PAIRS[0], arm=arm,
                          drop_generated=False, only_generated=True,
                          strata=None)
        d = r["drop"]
        print(f"  {label:22} {r['cases']:5} {r['sides']:5} "
              f"{r['residues']:9} {score.fmt(r['bound']['mean'])} "
              f"{score.fmt(r['free']['mean'])} {score.fmt(d['mean'])}   "
              f"[{score.fmt(d['lo'])}, {score.fmt(d['hi'])}]")

    print()
    print("  per case")
    print(f"    {'case':22} {'arm':9} {'difficulty':18} {'stratum':14} "
          f"{'sides':>5} {'bound':>9} {'free':>9} {'drop':>9}")
    kw = dict(arm=None, drop_generated=False, only_generated=True,
              strata=None)
    rb = score.pick(index[(FEATURE, bound)], **kw)
    rf = score.pick(index[(FEATURE, free)], **kw)
    cb, cf = score.per_case(rb), score.per_case(rf)
    meta = {}
    sides = {}
    for r in rb:
        meta[r["case"]] = (r["arm"], r["difficulty"], r["stratum"])
        sides[r["case"]] = sides.get(r["case"], 0) + 1
    for case in sorted(set(cb) & set(cf)):
        arm, difficulty, stratum = meta[case]
        print(f"    {case:22} {arm:9} {difficulty:18} {stratum:14} "
              f"{sides[case]:5} {score.fmt(cb[case])} "
              f"{score.fmt(cf[case])} {score.fmt(cb[case] - cf[case])}")


if __name__ == "__main__":
    main()
