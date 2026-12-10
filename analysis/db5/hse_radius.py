# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The half-sphere feature at the radius its own source reports.

`hse_discotope2` combines the two half-sphere neighbour counts as DiscoTope
2.0's Table S2 does, HSE = -0.5*UHS - 0.25*DHS. The radius the rest of this
package uses, 13 A, is the midpoint of the per-fold optimum that paper's
Table S3 reports for the upper count alone, k = 12 to 14 A. For the
combination itself the same table reports k = 16 to 18 A. So the feature as
computed is not the feature as published, and the gap has to be measured
rather than argued about.

This script recomputes nothing but the radius. `features.py --hse-radius`
writes a second and a third reading of the same files, in which every column
outside the half-sphere family is bit-identical to the frozen run; the control
below checks that, so a difference in the result can only come from the
radius. The statistics are score.py's own functions, called on one feature,
so they are the statistics of the frozen table and not a second
implementation of them.

The sign-test p is reported unadjusted. The Holm correction in the main table
is across the eleven features tested there; a second radius for one of them is
a sensitivity on that row, not a new family of tests.
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import score as score_mod                                      # noqa: E402

#: What the 'of gap' column may not be used for. The column is each
#: committed figure divided by the withdrawn standard, so it cannot be
#: read without the meaning that was withdrawn; it stays in the
#: repository as published, and this is printed where it is defined so
#: that the next regeneration carries the mark with it.
NOT_OUT = "not for a table outside this repository"

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or HERE.parents[1] / "work")

#: The one under test, and the two counts it is built from. The components are
#: reported because the same radius moves them and a reader would ask.
FEATURES = ("hse_discotope2", "hse_up", "hse_down")
#: Every other column of the frozen run, which the radius must not touch.
CONTROL = ("rsa", "ellipsoid_pi", "cx", "bfactor", "bfactor_z", "parker",
           "emini", "flexibility", "kolaskar_tongaonkar",
           "chou_fasman_turn")


def columns(paths):
    """A digest of every feature column, keyed by where it was read.

    A digest rather than the column itself: the four readings of 257 cases
    hold about ten million numbers, and the control only has to answer
    whether two runs wrote the same ones.
    """
    out = {}
    for path in paths:
        with open(path) as fh:
            for line in fh:
                rec = json.loads(line)
                if "error" in rec:
                    continue
                for which in ("receptor", "ligand"):
                    for n, chain in enumerate(rec[which]["chains"]):
                        for reading, table in chain["readings"].items():
                            for feature, column in table.items():
                                out[(rec["case"], which, n, reading,
                                     feature)] = hashlib.sha256(
                                    json.dumps(column).encode()).hexdigest()
    return out


def control(base, other, radius):
    """What the radius changed, column by column, against the frozen run."""
    shared = sorted(set(base) & set(other))
    if len(shared) != len(base) or len(shared) != len(other):
        print(f"  {radius:>4} A: {len(base)} columns frozen, {len(other)} "
              f"recomputed, {len(shared)} shared")
    for group, names in (("held", CONTROL), ("moved", FEATURES)):
        same = differ = 0
        for key in shared:
            if key[4] not in names:
                continue
            if base[key] == other[key]:
                same += 1
            else:
                differ += 1
        print(f"  {radius:>4} A  {group:<6} {len(names):2d} features: "
              f"{same:6d} columns identical, {differ:6d} changed")


def statistics(paths, states):
    """score.py's own statistics, computed for the half-sphere features."""
    sides, errors = score_mod.load_sides(paths, states)
    score_mod._SIDES = sides
    rows, srows = [], []
    for pair in score_mod.PAIRS:
        for reading in pair:
            for feature in FEATURES:
                rows.extend(score_mod.increments((feature, reading, pair)))
                if pair == score_mod.PAIRS[0]:
                    srows.extend(score_mod.secondary((feature, reading)))
    return (score_mod.by(rows), score_mod.by(srows),
            len(sides), len(errors))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--states", type=Path,
                    default=HERE / "unbound_states.jsonl")
    ap.add_argument("--radii", type=float, nargs="*", default=[16.0, 18.0],
                    help="the radii to compare against the frozen run")
    args = ap.parse_args()

    states = score_mod.load_states(args.states)
    frozen = sorted((ROOT / "db5").glob("features.*.jsonl"))
    if not frozen:
        raise SystemExit(
            f"no frozen feature files under {ROOT / 'db5'}; build them "
            f"with db5/features.py --shards 4 --shard 0..3 as "
            f"analysis/README.md describes")

    runs = [(13.0, frozen)]
    for radius in args.radii:
        tag = f"{radius:g}".replace(".", "")
        paths = sorted((ROOT / "db5").glob(f"features_hse{tag}.*.jsonl"))
        if not paths:
            raise SystemExit(f"no feature files for {radius} A; run "
                             f"features.py --hse-radius {radius:g}")
        runs.append((radius, paths))

    print("hse_discotope2 at three neighbour radii, on Docking Benchmark 5.5")
    print("13 A is the frozen run. 16 and 18 A are the per-fold optima "
          "DiscoTope 2.0's")
    print("Table S3 reports for this combination. Nothing else differs "
          "between the runs.")
    print()

    print("== control: what the radius touched ==")
    base = columns(frozen)
    for radius, paths in runs[1:]:
        control(base, columns(paths), radius)
    print("  'held' are the ten columns outside the half-sphere family. A "
          "single changed")
    print("  column there would mean the comparison is not a comparison of "
          "radii.")
    print()

    bound, free = score_mod.PAIRS[0]
    computed = {}
    for radius, paths in runs:
        index, sindex, n_sides, n_err = statistics(paths, states)
        computed[radius] = (index, sindex)
        print(f"  {radius:>4} A: {n_sides} sides, "
              f"{n_err} cases unmeasurable", file=sys.stderr)

    for pair in score_mod.PAIRS:
        print(f"== {pair[0]} against {pair[1]}, main arm ==")
        print(f"  {'feature':<18}{'radius':>8}{'bound':>9}{'free':>9}"
              f"{'drop':>9}{'95% CI of drop':>22}{'of gap':>9}"
              f"{'+/-/tie':>16}{'p':>11}{'cases':>7}{'sides':>7}"
              f"{'residues':>10}")
        for feature in FEATURES:
            for radius, _ in runs:
                c = score_mod.compare(computed[radius][0], feature, pair)
                md = c["drop"]
                print(f"  {feature:<18}{radius:8.0f}"
                      f"{score_mod.fmt(c['bound']['mean'], 9)}"
                      f"{score_mod.fmt(c['free']['mean'], 9)}"
                      f"{score_mod.fmt(md['mean'], 9)}"
                      f"  [{score_mod.fmt(md['lo'], 8)},"
                      f"{score_mod.fmt(md['hi'], 8)}]"
                      f"{md['mean'] / score_mod.YARDSTICK * 100:+8.1f}%"
                      f"{c['pos']:6d}/{c['neg']:4d}/{c['tie']:4d}"
                      f"{c['p']:11.2e}{c['cases']:7d}{c['sides']:7d}"
                      f"{c['residues']:10d}")
            print()
        print("  Columns are those of the main table in db5_tables.txt, "
              "except that p is")
        print("  unadjusted here. 'of gap' is the drop as a percentage of "
              "0.05 of AUC, the")
        print("  distance between the best two algorithms in Rahman et al. "
              "2016.")
        print("  That standard is withdrawn, its source unverified: see "
              "`analysis/corrections.txt`.")
        print("  The column is kept as published and is "
              + NOT_OUT + ".")
        print()

    print("== secondary statistics, main arm: the feature given "
          "accessibility ==")
    print(f"  {'feature':<18}{'radius':>8}{'AUC bound':>11}{'AUC free':>11}"
          f"{'cond bound':>12}{'cond free':>11}{'rho|rsa bound':>15}"
          f"{'rho|rsa free':>14}{'cases':>7}")
    for feature in FEATURES:
        for radius, _ in runs:
            sindex = computed[radius][1]
            rb = score_mod.pick(sindex[(feature, bound)])
            rf = score_mod.pick(sindex[(feature, free)])
            cells = []
            for key in ("auc", "conditional_auc", "partial_rho"):
                for side_rows in (rb, rf):
                    cells.append(
                        score_mod.summarise(side_rows, key=key)["mean"])
            print(f"  {feature:<18}{radius:8.0f}"
                  f"{score_mod.fmt(cells[0], 11, 4, False)}"
                  f"{score_mod.fmt(cells[1], 11, 4, False)}"
                  f"{score_mod.fmt(cells[2], 12, 4, False)}"
                  f"{score_mod.fmt(cells[3], 11, 4, False)}"
                  f"{score_mod.fmt(cells[4], 15)}"
                  f"{score_mod.fmt(cells[5], 14)}"
                  f"{len({r['case'] for r in rb}):7d}")
        print()
    print("  AUC and the conditional AUC are not centred on zero: 0.5 is "
          "chance for both.")
    print()

    print("== the drop, radius against radius ==")
    for feature in FEATURES:
        drops = {}
        for radius, _ in runs:
            c = score_mod.compare(computed[radius][0], feature,
                                  score_mod.PAIRS[0])
            drops[radius] = c["drop"]["mean"]
        ref = drops[13.0]
        parts = "  ".join(
            f"{r:g} A {d:+.4f} ({d - ref:+.4f} against 13 A)"
            for r, d in sorted(drops.items()))
        print(f"  {feature:<18}{parts}")
    print()
    print("  The reading to take is the sign and the size of the drop, not "
          "its rank: a")
    print("  feature whose drop is indistinguishable from zero at every "
          "radius carries no")
    print("  bound-state artefact at any of them, and one whose drop moves "
          "with the radius")
    print("  would mean the published radius has to be the main analysis.")


if __name__ == "__main__":
    main()
