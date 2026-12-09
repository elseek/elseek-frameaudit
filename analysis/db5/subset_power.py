# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""How few cases still show the bound-against-free drop, and how often.

The minimal example in `minimal/` has to run in a capsule a reviewer
launches, so it carries fifteen cases rather than the hundred and eighty the
analysis rests on. Fifteen is a number this script measured: it says, for
each subset size, how often a subset of that size reproduces the drop's
direction and how often it reaches nominal significance on its own.

The two questions are separate and the answers differ sharply, which is the
reason for measuring rather than asserting. Direction is a property of the
effect and survives almost any subset. Significance is a property of the
sample size, and at fifteen cases an exact sign test fails to clear 0.05 in
a quarter of draws through sampling alone. A reviewer who runs the example
and reads a p-value above 0.05 has not found a failure to reproduce, and
`minimal/README.md` says so because of what is measured here.

What this does not do is choose the fifteen cases. They are the first
fifteen identifiers in ascending order, a rule `minimal/cases.txt` states
and that no result informed. The draws here are random so that the power
they report is the power of a size, not of one particular set; the seed is
fixed so that the report is reproducible.

Everything comes from `db5_increments.tsv.gz`, which is committed, so this
runs from a clean checkout with no coordinates and no cache.
"""
import argparse
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import score as sc                                             # noqa: E402

#: The figure the example reproduces.
FEATURE = "bfactor_z"
#: The subset sizes worth reporting: below six an exact sign test cannot
#: reach 0.05 at all, and above thirty the question has been answered.
SIZES = tuple(range(6, 31))
#: Draws per size. Two hundred puts the standard error of a reported
#: fraction under four points, which is finer than the decisions it informs.
DRAWS = 200
#: Fixed so that the report is reproducible. It is not a parameter of the
#: method; it selects nothing but the draws. Each row is drawn from the seed
#: offset by its own size, so adding or removing a size leaves the other
#: rows of the table as they were.
SEED = 11
#: Nominal significance, as the rest of the analysis uses it.
ALPHA = 0.05


#: The reading pair the main analysis and the minimal example both use,
#: `score.PAIRS[0]`, named here so that this script and `minimal/
#: reproduce.py` cannot drift apart silently.
PAIR = 0


def per_case_drops(index, pair, **kw):
    """One drop per case: bound minus free, over the sides it contributes."""
    bound, free = pair
    cb = sc.per_case(sc.pick(index[(FEATURE, bound)], **kw))
    cf = sc.per_case(sc.pick(index[(FEATURE, free)], **kw))
    shared = sorted(set(cb) & set(cf))
    return {case: cb[case] - cf[case] for case in shared}


def allowance(size):
    """The most negatives an exact two-sided sign test tolerates at ALPHA.

    Printed beside the power because it explains the one feature of the
    table that otherwise reads as noise: power does not rise monotonically
    with the number of cases. The exact test's critical count moves in
    whole steps, so eleven cases admit at most one negative while twelve
    admit two, and a size just below a step is weaker than one just above
    it even though it holds more cases.
    """
    for k in range(size + 1):
        if sc.binom_two_sided(k, size) >= ALPHA:
            return k - 1
    return size


def power(drops, size, draws, rng):
    """For one subset size: how often the sign holds, how often p clears.

    Reported as counts rather than rates so that the denominator is on the
    page beside them.
    """
    cases = sorted(drops)
    positive = clears = 0
    for _ in range(draws):
        taken = rng.sample(cases, size)
        values = [drops[c] for c in taken]
        pos, neg, _tie, p = sc.sign_test(values)
        if sum(values) / len(values) > 0:
            positive += 1
        if p < ALPHA and pos > neg:
            clears += 1
    return positive, clears


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--increments", type=Path,
                    default=HERE / "db5_increments.tsv.gz")
    ap.add_argument("--draws", type=int, default=DRAWS)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()

    rows = sc.read_table(args.increments)
    index = {}
    for r in rows:
        index.setdefault((r["feature"], r["reading"]), []).append(r)
    pair = sc.PAIRS[PAIR]
    whole = sc.compare(index, FEATURE, pair)
    drops = per_case_drops(index, pair)

    print(f"how few cases still show the {FEATURE} drop")
    print(f"source {args.increments.name}; {args.draws} draws per size; "
          f"seed {args.seed}; sign test at alpha {ALPHA}")
    print()
    print(f"the whole main arm: {whole['cases']} cases, "
          f"{whole['sides']} sides, {whole['residues']} residues")
    print(f"  bound {whole['bound']['mean']:+.4f}   "
          f"free {whole['free']['mean']:+.4f}   "
          f"drop {whole['drop']['mean']:+.4f} "
          f"[{whole['drop']['lo']:+.4f}, {whole['drop']['hi']:+.4f}]")
    print(f"  sign test {whole['pos']}+ {whole['neg']}- "
          f"p {whole['p']:.3g}")
    print()
    print("  n   draws   direction held   p < 0.05   negatives p allows")
    for size in SIZES:
        if size > len(drops):
            break
        positive, clears = power(drops, size, args.draws,
                                 random.Random(args.seed + size))
        print(f"{size:>4}   {args.draws:>5}   "
              f"{positive:>6} {positive / args.draws:>7.1%}   "
              f"{clears:>5} {clears / args.draws:>6.1%}   "
              f"{allowance(size):>12}")
    print()
    print("the example carries fifteen cases, where the direction is what "
          "reproduces and the p-value is not required to")
    return 0


if __name__ == "__main__":
    sys.exit(main())
