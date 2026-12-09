# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""One figure of the paper, recomputed from coordinates and checked.

The figure is the bound-against-free drop in the incremental AUC of
`bfactor_z` over accessibility, on the fifteen cases `cases.txt` names. It is
computed by the same functions as the full run: this file loads
`../score.py` and calls its `load_sides`, `increments` and `compare`, so the
statistic is the published one rather than a second implementation of it.

What it then does is compare the result with `expected.tsv`, which holds the
figure as the run behind the paper produced it, and say whether the two
agree. A mismatch is reported with both numbers, because a reviewer needs to
see what differed and by how much, not a bare failure.

The tolerance is 1e-4 of AUC. The arithmetic is deterministic given the same
inputs, so an exact match is the normal outcome; the tolerance is there for
a different BLAS, which can move the last digits of a logistic fit.
"""
import argparse
import csv
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FEATURE = "bfactor_z"
TOLERANCE = 1e-4
#: The columns compared, and whether each is a figure or a count.
FIGURES = ("bound", "free", "drop", "lo", "hi")
COUNTS = ("pos", "neg", "cases", "sides", "residues")


def score_module():
    """`../score.py`, imported by path so its functions can be reused."""
    spec = importlib.util.spec_from_file_location(
        "db5score", HERE.parent / "score.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["db5score"] = module
    spec.loader.exec_module(module)
    return module


def measured(features, states):
    """The one row, computed from the per-case feature records."""
    score = score_module()
    pair = score.PAIRS[0]
    sides, errors = score.load_sides([features], score.load_states(states))
    if not sides:
        raise SystemExit(f"no sides in {features}: has features.py run?")
    score._SIDES = sides
    rows = []
    for reading in pair:
        rows.extend(score.increments((FEATURE, reading, pair)))
    if not rows:
        raise SystemExit(
            f"{FEATURE} is not measurable on these cases; "
            f"{len(sides)} sides, {len(errors)} unreadable")
    got = score.compare(score.by(rows), FEATURE, pair)
    return {"bound": got["bound"]["mean"], "free": got["free"]["mean"],
            "drop": got["drop"]["mean"], "lo": got["drop"]["lo"],
            "hi": got["drop"]["hi"], "p": got["p"], "pos": got["pos"],
            "neg": got["neg"], "cases": got["cases"], "sides": got["sides"],
            "residues": got["residues"]}


def expectation(path):
    """The figure as the run behind the paper produced it."""
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if not r["quantity"].startswith("#")]
    return {r["quantity"]: float(r["value"]) for r in rows}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", type=Path,
                    default=HERE / "work" / "features.jsonl")
    ap.add_argument("--states", type=Path,
                    default=HERE.parent / "unbound_states.jsonl")
    ap.add_argument("--expected", type=Path, default=HERE / "expected.tsv")
    args = ap.parse_args()

    got = measured(args.features, args.states)
    want = expectation(args.expected)

    print(f"Docking Benchmark 5.5, {int(got['cases'])} cases of the main "
          f"arm, {int(got['sides'])} sides, "
          f"{int(got['residues'])} residues")
    print(f"{FEATURE} over accessibility, out of sample, one value per side, "
          f"averaged over cases")
    print()
    print(f"  {'quantity':<12}{'recomputed':>13}{'expected':>13}"
          f"{'difference':>13}")
    bad = []
    for name in FIGURES + COUNTS:
        mine, theirs = got[name], want[name]
        delta = mine - theirs
        ok = abs(delta) <= (TOLERANCE if name in FIGURES else 0)
        if not ok:
            bad.append(name)
        places = 4 if name in FIGURES else 0
        print(f"  {name:<12}{mine:>13.{places}f}{theirs:>13.{places}f}"
              f"{delta:>+13.{places + 1}f}{'' if ok else '   <- differs'}")
    print(f"  {'p':<12}{got['p']:>13.2e}{want['p']:>13.2e}")
    print()
    if bad:
        print("DOES NOT MATCH: " + ", ".join(bad))
        print("The figures above are what this run produced. Report both "
              "columns rather")
        print("than either alone: a difference in `residues` means the "
              "coordinates read")
        print("differently, and a difference in `drop` alone means the "
              "arithmetic did.")
        return 1
    print(f"MATCHES to within {TOLERANCE} of AUC.")
    print("The drop is the whole of the feature's apparent skill: it scores "
          f"{got['bound']:+.4f}")
    print("over accessibility on the bound coordinates and "
          f"{got['free']:+.4f} on the unbound")
    print("coordinates of the same protein, over the same residues, against "
          "the same")
    print("labels. The full run of 177 cases gives +0.0833 "
          "[+0.0695, +0.0972]; see")
    print("README.md for why fifteen cases are enough to see it and what "
          "they cannot say.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
