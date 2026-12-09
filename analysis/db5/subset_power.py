# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""How few cases still show the bound-against-free drop, and how often.

The minimal example in `minimal/` has to run in a capsule a reviewer
launches, so it carries fifteen cases rather than the hundred and
seventy-seven the analysis rests on. Fifteen has to be a measured number,
and what is measured has to be the quantity the example actually computes.

That last point is the whole reason this script reads the feature cache
rather than the committed table of per-side increments. The increment is
out-of-fold with the case as the held-out unit, so the fit behind each
case's value pools every other case in the run. On the full arm that is a
hundred and seventy-six cases; on the example's fifteen it is fourteen.
Restricting the committed table to a subset would average a full-arm fit
over fewer cases, which is a different and easier quantity. Running the
subset through `score.increments` reproduces what a reviewer sees:
`expected.tsv` to the digit.

Two questions, with sharply different answers. Direction is a property of
the effect and survives almost any subset. Nominal significance is a
property of the sample, and at fifteen cases an exact sign test fails to
clear 0.05 in a quarter of draws through sampling alone. A reviewer who
runs the example and reads a p-value above 0.05 has not found a failure to
reproduce, and `minimal/README.md` says so because of what is measured
here.

The random draws do not choose the fifteen cases. Those are a prefix of the
identifier order, a rule `minimal/cases.txt` states, and the prefix walk
below reports every size that rule accepts or rejects so that it can be
checked rather than taken on trust. The draws measure what a size is worth;
the walk measures what the shipped set is worth.
"""
import argparse
import os
import random
import sys
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import score as sc                                             # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK") or HERE.parents[1] / "work")
#: The figure the example reproduces.
FEATURE = "bfactor_z"
#: The reading pair the main analysis and the example both use.
PAIR = 0
#: The subset sizes worth reporting: below six an exact sign test cannot
#: reach 0.05 at all, and above thirty the question has been answered.
SIZES = tuple(range(6, 31))
#: Draws per size. Two hundred puts the standard error of a reported
#: fraction under four points, which is finer than the decisions it informs.
DRAWS = 200
#: Fixed so that the report is reproducible. It is not a parameter of the
#: method; it selects nothing but the draws. Each size draws from the seed
#: offset by itself, so adding or removing a size leaves the other rows of
#: the table as they were.
SEED = 11
#: Nominal significance, as the rest of the analysis uses it.
ALPHA = 0.05

_SIDES = None


def start(sides):
    global _SIDES
    _SIDES = sides


def subset(cases):
    """The comparison as a run on these cases alone would produce it."""
    keep = set(cases)
    sc._SIDES = [s for s in _SIDES if s.case in keep]
    pair = sc.PAIRS[PAIR]
    rows = []
    for reading in pair:
        rows.extend(sc.increments((FEATURE, reading, pair)))
    if not rows:
        return None
    return sc.compare(sc.by(rows), FEATURE, pair)


def one_draw(task):
    """One random subset of one size; returns what the sign and p did."""
    size, index = task
    rng = random.Random(SEED + size * 1000 + index)
    got = subset(rng.sample(_POOL, size))
    if got is None:
        return size, False, False, 0
    return (size, got["drop"]["mean"] > 0,
            got["p"] < ALPHA and got["pos"] > got["neg"], got["cases"])


def allowance(size):
    """The most negatives an exact two-sided sign test tolerates at ALPHA.

    Printed beside the power because it explains the one feature of the
    table that otherwise reads as noise: power does not rise monotonically
    with the number of cases. The exact test's critical count moves in whole
    steps, so eleven cases admit at most one negative while twelve admit
    two, and a size just below a step is weaker than one just above it even
    though it holds more cases.
    """
    for k in range(size + 1):
        if sc.binom_two_sided(k, size) >= ALPHA:
            return k - 1
    return size


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", type=Path, nargs="*",
                    default=sorted((ROOT / "db5").glob("features.*.jsonl")))
    ap.add_argument("--states", type=Path,
                    default=HERE / "unbound_states.jsonl")
    ap.add_argument("--draws", type=int, default=DRAWS)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    if not args.features:
        raise SystemExit(
            f"no feature records under {ROOT / 'db5'}; build them with "
            f"db5/features.py as analysis/README.md describes")
    states = sc.load_states(args.states)
    sides, errors = sc.load_sides(args.features, states)
    print(f"{len(sides)} sides loaded; {len(errors)} cases unmeasurable",
          file=sys.stderr)

    start(sides)
    whole = subset({s.case for s in sides})
    pool = sorted(sc.per_case(sc.pick(
        [r for r in sc.read_table(HERE / "db5_increments.tsv.gz")
         if r["feature"] == FEATURE
         and r["reading"] == sc.PAIRS[PAIR][0]])))
    global _POOL
    _POOL = pool

    print(f"how few cases still show the {FEATURE} drop")
    print("each subset is refitted, as a run on those cases alone would "
          "be, not averaged")
    print(f"from the whole arm's fit; {args.draws} draws per size; seed "
          f"{SEED}; sign test at alpha {ALPHA}")
    print()
    print(f"the whole main arm: {whole['cases']} cases, "
          f"{whole['sides']} sides, {whole['residues']} residues")
    print(f"  bound {whole['bound']['mean']:+.4f}   "
          f"free {whole['free']['mean']:+.4f}   "
          f"drop {whole['drop']['mean']:+.4f} "
          f"[{whole['drop']['lo']:+.4f}, {whole['drop']['hi']:+.4f}]")
    print(f"  sign test {whole['pos']}+ {whole['neg']}- p {whole['p']:.3g}")
    print(f"  drawn from {len(pool)} cases, the ones the main arm compares")
    print()

    tasks = [(size, i) for size in SIZES if size <= len(pool)
             for i in range(args.draws)]
    held = {}
    with Pool(args.workers, initializer=start, initargs=(sides,)) as pool_:
        for size, positive, clears, got in pool_.imap_unordered(
                one_draw, tasks, chunksize=16):
            row = held.setdefault(size, [0, 0, 0])
            row[0] += int(positive)
            row[1] += int(clears)
            row[2] += got
    print("  n   draws   direction held   p < 0.05   negatives p allows")
    for size in sorted(held):
        positive, clears, _got = held[size]
        print(f"{size:>4}   {args.draws:>5}   "
              f"{positive:>6} {positive / args.draws:>7.1%}   "
              f"{clears:>5} {clears / args.draws:>6.1%}   "
              f"{allowance(size):>12}")
    print()

    print("the first n cases in ascending order, which is the rule "
          "cases.txt states")
    print("  n   drop              95% CI        p      holds ours  "
          "ours holds  p<0.05  passes")
    first = None
    for size in SIZES:
        if size > len(_POOL):
            break
        got = subset(_POOL[:size])
        inside = (got["drop"]["lo"] <= whole["drop"]["mean"]
                  <= got["drop"]["hi"])
        contained = (whole["drop"]["lo"] <= got["drop"]["mean"]
                     <= whole["drop"]["hi"])
        clears = got["p"] < ALPHA
        passes = inside and contained and clears
        if passes and first is None:
            first = size
        print(f"{size:>4}   {got['drop']['mean']:+.4f}  "
              f"[{got['drop']['lo']:+.4f},{got['drop']['hi']:+.4f}]  "
              f"{got['p']:>8.1e}  "
              f"{'yes' if inside else 'no':>10}  "
              f"{'yes' if contained else 'no':>10}  "
              f"{'yes' if clears else 'no':>6}  "
              f"{'yes' if passes else 'no':>6}")
    print()
    print(f"the smallest prefix meeting all three conditions: {first}")
    if first is not None:
        shipped = next((n for n in SIZES
                        if n > first and allowance(n) > allowance(first)),
                       first)
        rate = {n: held[n][1] / args.draws for n in held}
        print(f"the shipped example carries {shipped}, which is not that "
              f"minimum and is not meant")
        print(f"to be. The exact test's critical count steps at {shipped} "
              f"-- {allowance(shipped)} negatives tolerated rather than")
        print(f"{allowance(first)} -- and the power above is "
              + ", ".join(f"{rate[n]:.1%} at {n}"
                          for n in range(first, shipped + 1) if n in rate))
        print(f"so {shipped} is the first size past the step that follows "
              f"the minimum.")
    print("The direction is what a prefix reproduces; its p-value is not "
          "required to.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
