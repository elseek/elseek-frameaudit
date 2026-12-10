# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""What the displacement parameter does at the interface, and away from it.

The measurement that precedes this one says that the standardised B column
discriminates interface residues when it is read from the complex and not when
it is read from an unbound structure of the same chain. It does not say why,
and a reader is entitled to the distribution behind the figure rather than the
figure alone: an antibody or a partner protein in contact restrains exactly
the residues it covers, so their displacement parameters should fall in the
bound coordinates and should be unremarkable in the free ones.

So the same residues are split by their own label instead of being handed to a
classifier. Four distributions come out, the interface and the rest under each
of the two readings, and the quantity reported beside them is the difference
between the two groups, which is what an AUC of this feature is a monotone
summary of.

Nothing is redefined to get here. The sides are the main analysis's own, by
`score.pick` at its defaults; the residues of a side are the ones
`score.frames` keeps, so the two readings run on one residue set; the label is
the benchmark contact label already in the feature shards; the feature is
`bfactor_z` as the shards carry it, standardised within the chain. The
interval is `cluster_mean`, clustered on the case, because the two sides of a
case share a complex. Quartiles are reported for the shape of the
distributions and no cut is taken on them.

The output is one long table. A row with unit `side` is one side under one
reading, a row with unit `case` pools the residues of a case and averages its
sides' differences, and the two rows with unit `all` pool every residue and
carry the interval. Reading the three units together is the point: the sign of
the effect has to survive the change of unit, and the interval on the `all`
row is built from the case means, so it is the `case` rows it summarises.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE))

import score                                                   # noqa: E402

FEATURE = "bfactor_z"
OUT = HERE / "db5_mechanism.tsv"
COLUMNS = ("unit", "case", "side", "arm", "difficulty", "stratum", "reading",
           "n_interface", "n_other",
           "interface_q1", "interface_median", "interface_q3",
           "interface_mean",
           "other_q1", "other_median", "other_q3", "other_mean",
           "diff_mean", "diff_median", "ci_lo", "ci_hi")


def num(x, places=4):
    if x is None or not np.isfinite(x):
        return ""
    return f"{x:.{places}f}"


def quartiles(v):
    if not len(v):
        return (None, None, None, None)
    q1, med, q3 = (float(x) for x in np.percentile(v, (25, 50, 75)))
    return q1, med, q3, float(v.mean())


def row(unit, reading, interface, other, *, case="", side="", arm="",
        difficulty="", stratum="", diff_mean=None, diff_median=None,
        ci=(None, None)):
    i1, imed, i3, imean = quartiles(interface)
    o1, omed, o3, omean = quartiles(other)
    if diff_mean is None and len(interface) and len(other):
        diff_mean = imean - omean
    if diff_median is None and len(interface) and len(other):
        diff_median = imed - omed
    return (unit, case, side, arm, difficulty, stratum, reading,
            str(len(interface)), str(len(other)),
            num(i1), num(imed), num(i3), num(imean),
            num(o1), num(omed), num(o3), num(omean),
            num(diff_mean), num(diff_median), num(ci[0]), num(ci[1]))


def main():
    states = score.load_states(HERE / "unbound_states.jsonl")
    paths = sorted((score.ROOT / "db5").glob("features.*.jsonl"))
    if not paths:
        raise SystemExit(
            "no feature shards under the work directory; run "
            "analysis/db5/features.py first, as analysis/README.md says")
    sides, errors = score.load_sides(paths, states)

    # The main analysis's own subset, by its own function at its own defaults.
    view = [{"arm": s.arm, "generated": s.generated, "stratum": s.stratum,
             "difficulty": s.difficulty, "loss": s.loss, "case": s.case,
             "side": s} for s in sides]
    kept = [r["side"] for r in score.pick(view)]

    bound, free = score.PAIRS[0]
    built = score.frames(kept, FEATURE, score.PAIRS[0])

    print(f"Docking Benchmark 5.5: {FEATURE} at the interface and away from it")
    print(f"feature shards {len(paths)}   sides read {len(sides)}   "
          f"errors {len(errors)}")
    print(f"sides in the main subset {len(kept)}   "
          f"sides that yield both readings {len(built)}   "
          f"cases {len({s.case for s, _, _ in built})}")
    print(f"reading {bound} against {free}; the label is the benchmark's own "
          "contact label")
    print()

    rows = []
    pooled = {bound: ([], []), free: ([], [])}
    per_side = {bound: [], free: []}
    cases = []
    by_case = {}

    for s, cols, y in built:
        cases.append(s.case)
        for reading in (bound, free):
            v = cols[reading][:, 1]
            interface, other = v[y], v[~y]
            pooled[reading][0].append(interface)
            pooled[reading][1].append(other)
            per_side[reading].append(float(interface.mean() - other.mean()))
            by_case.setdefault((s.case, reading), ([], []))
            by_case[(s.case, reading)][0].append(interface)
            by_case[(s.case, reading)][1].append(other)
            rows.append(row("side", reading, interface, other,
                            case=s.case, side=s.side, arm=s.arm,
                            difficulty=s.difficulty, stratum=s.stratum))

    summary = {}
    for reading in (bound, free):
        interface = np.concatenate(pooled[reading][0])
        other = np.concatenate(pooled[reading][1])
        ci = score.cluster_mean(per_side[reading], cases)
        summary[reading] = (interface, other, ci)

    for (case, reading), (i_parts, o_parts) in sorted(by_case.items()):
        interface = np.concatenate(i_parts)
        other = np.concatenate(o_parts)
        idx = [k for k, c in enumerate(cases) if c == case]
        mean = float(np.mean([per_side[reading][k] for k in idx]))
        rows.append(row("case", reading, interface, other,
                        case=case, diff_mean=mean))

    for reading in (bound, free):
        interface, other, ci = summary[reading]
        rows.append(row("all", reading, interface, other,
                        diff_mean=ci["mean"], ci=(ci["lo"], ci["hi"])))

    with OUT.open("w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    print(f"  {'reading':14} {'group':10} {'residues':>9} {'q1':>9} "
          f"{'median':>9} {'q3':>9} {'mean':>9}")
    for reading in (bound, free):
        interface, other, _ = summary[reading]
        for name, v in (("interface", interface), ("other", other)):
            q1, med, q3, mean = quartiles(v)
            print(f"  {reading:14} {name:10} {len(v):9} {q1:+9.4f} "
                  f"{med:+9.4f} {q3:+9.4f} {mean:+9.4f}")
    print()
    print(f"  {'reading':14} {'cases':>5} {'sides':>5} "
          f"{'interface minus other':>22}   {'95% CI':>22}")
    for reading in (bound, free):
        _, _, ci = summary[reading]
        print(f"  {reading:14} {ci['clusters']:5} {ci['n']:5} "
              f"{score.fmt(ci['mean'], width=22)}   "
              f"[{score.fmt(ci['lo'])}, {score.fmt(ci['hi'])}]")
    print()
    print(f"  rows written to {OUT.name}: "
          f"{sum(1 for r in rows if r[0] == 'side')} side, "
          f"{sum(1 for r in rows if r[0] == 'case')} case, "
          f"{sum(1 for r in rows if r[0] == 'all')} all")


if __name__ == "__main__":
    main()
