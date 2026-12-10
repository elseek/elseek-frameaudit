# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The same increments with the held-out unit enlarged to the component.

`fold_check.py` found that chains outlive the case: a chain of one case is a
chain of another, so holding out a case leaves that chain's coordinates in the
pool the fit is made on. The design's answer, written into
`../../docs/db5_design.md` after the audit and marked there as added after it,
is a sensitivity rather than a new primary estimate: hold out the whole
connected component of cases linked by a shared chain, and report the result
beside the pre-registered figure whichever way it comes out.

Only the training pool changes. The evaluation units, the residues, the
labels, the orientation constants, the cluster-robust interval and the sign
test are the ones `score.py` already uses, and the primary estimate is read
back from its committed table rather than recomputed, so that the two columns
of every row below differ in one thing only.
"""
import argparse
import os
import sys
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))

import fold_check                                              # noqa: E402
import score                                                   # noqa: E402

from episieve.featscore import (cluster_mean, logistic_fit,     # noqa: E402
                                logistic_score)
from episieve.benchmark import roc_auc                          # noqa: E402

#: Case to the component it belongs to. Set in the parent before the pool is
#: created, so the workers inherit it with the residue tables.
_GROUP = {}


def components(table, arm):
    """Case to component, from the audit's own grouping."""
    audit = fold_check.benchmark_path(table, arm)
    out = {}
    for n, group in enumerate(audit["linked"]):
        for case in group:
            out[case] = f"g{n}"
    return out, audit


def increments(task):
    """`score.increments`, with the component held out instead of the case.

    The body is the design's, kept line for line where it can be: the same
    frames, the same minimum pool, the same two fits, the same per-side
    evaluation. What differs is the key the folds are cut on.
    """
    feature, reading, pair = task
    built = score.frames(score._SIDES, feature, pair)
    if len(built) < 10:
        return []
    X = np.vstack([c[1][reading] for c in built])
    Y = np.concatenate([c[2] for c in built]).astype(float)
    bound = np.cumsum([0] + [len(c[2]) for c in built])
    by_group = defaultdict(list)
    for i, (s, _, _) in enumerate(built):
        by_group[_GROUP.get(s.case, s.case)].append(i)
    rows = []
    for unit, members in by_group.items():
        held = np.zeros(len(Y), dtype=bool)
        for i in members:
            held[bound[i]:bound[i + 1]] = True
        if (~held).sum() < 100:
            continue
        tx, ty = X[~held], Y[~held]
        w_base = logistic_fit(tx[:, :1], ty)
        w_full = logistic_fit(tx, ty)
        for i in members:
            s, cols, y = built[i]
            x = cols[reading]
            a_base = roc_auc(logistic_score(x[:, :1], w_base), y)
            a_full = roc_auc(logistic_score(x, w_full), y)
            rows.append({
                "feature": feature, "reading": reading, "case": s.case,
                "side": s.side, "arm": s.arm, "difficulty": s.difficulty,
                "stratum": s.stratum,
                "generated": int(s.generated),
                "scop_redundant": int(s.scop_redundant),
                "unit": unit, "unit_cases": len(set(
                    built[j][0].case for j in members)),
                "irmsd": s.irmsd, "loss": round(s.loss, 4),
                "n_residues": int(len(y)), "n_contact": int(y.sum()),
                "auc_base": round(float(a_base), 6),
                "auc_full": round(float(a_full), 6),
                "gain": round(float(a_full - a_base), 6),
            })
    return rows


def line(label, cell, width=34):
    md = cell["drop"]
    return (f"  {label:<{width}}{score.fmt(cell['bound']['mean'], 9)}"
            f"{score.fmt(cell['free']['mean'], 9)}"
            f"{score.fmt(md['mean'], 9)}"
            f"  [{score.fmt(md['lo'], 8)},{score.fmt(md['hi'], 8)}]"
            f"{cell['pos']:6d}/{cell['neg']:4d}/{cell['tie']:4d}"
            f"{cell['p']:11.2e}{cell['cases']:7d}{cell['sides']:7d}")


def head(width=34):
    return (f"  {'':<{width}}{'bound':>9}{'free':>9}{'drop':>9}"
            f"{'95% CI of drop':>22}{'+/-/tie':>16}{'p':>11}"
            f"{'cases':>7}{'sides':>7}")


def report(primary, sensitivity, audit, out_path):
    """The two estimates side by side, one pair of rows per feature."""
    out = []
    add = out.append
    add("The same increments with the held-out unit enlarged to the component")
    add("=" * 70)
    add("")
    add("`fold_check.txt` found that a chain of one case is often a chain of")
    add("another, so the pre-registered fold - the case - leaves a recurring")
    add("chain's coordinates in the pool it fits on. This is the sensitivity")
    add("`../../docs/db5_design.md` specifies for that finding, added there")
    add("after the audit and marked as added after it.")
    add("")
    add("ONE THING CHANGES: which cases are withheld from the fit. The")
    add("evaluation units, residues, labels, feature orientations, the")
    add("cluster-robust interval and the exact sign test are the design's,")
    add("and the pre-registered row is read back from the committed table")
    add("rather than recomputed.")
    add("")
    add("NEITHER ROW IS THE OTHER'S CORRECTION. The case-level estimate is")
    add("the primary one and it is not withdrawn, restated or re-cut. The")
    add("component-level estimate is a sensitivity and is reported whichever")
    add("way it comes out.")
    add("")
    add("The unit the sensitivity uses")
    add("-" * 70)
    add("")
    add(f"  cases in the arm                       {audit['cases']}")
    add(f"  cases that lose their own fold         "
        f"{len(audit['affected'])}")
    add(f"  components of more than one case       {len(audit['linked'])}")
    add(f"  cases that keep a fold of their own    {audit['alone']}")
    add(f"  folds, case level                      {audit['cases']}")
    add(f"  folds, component level                 "
        f"{audit['alone'] + len(audit['linked'])}")
    add("")
    add("  component sizes: "
        + ", ".join(str(len(g)) for g in audit["linked"]))
    add("")
    moves = []
    for pair in score.PAIRS:
        bound, free = pair
        add(f"== {bound} against {free} ==")
        add("")
        add(head())
        for feature in score.TESTED:
            cells = [("case level, pre-registered", primary),
                     ("component level, sensitivity", sensitivity)]
            add(f"  {feature}")
            for label, index in cells:
                cell = score.compare(index, feature, pair)
                add(line("    " + label, cell))
            a = score.compare(primary, feature, pair)
            b = score.compare(sensitivity, feature, pair)
            moved = b["drop"]["mean"] - a["drop"]["mean"]
            affected = len(set(audit["affected"])
                           & set(case_set(primary, feature, pair)))
            add(f"      the sensitivity moves the drop by "
                f"{moved:+.6f}; {affected} of {a['cases']} cases lose their "
                f"own fold")
            moves.append((abs(moved), feature, bound, moved))
        add("")
        add("  Absolute AUC stands beside every difference, as the design")
        add("  requires: a difference of increments is not a performance.")
        add("  The move is printed to six places so that a reader can see")
        add("  whether it is small or merely rounded.")
        add("")
    add("The largest move the sensitivity makes")
    add("-" * 70)
    add("")
    for size, feature, reading, moved in sorted(moves, reverse=True)[:4]:
        add(f"  {feature:<24}{reading:<18}{moved:+.6f}")
    add("")
    add("  Read in the direction the design fixed: the sensitivity is")
    add("  reported whichever way it comes out, and this is the way it came")
    add("  out. The leakage identifier matching can see is removed and the")
    add("  figures do not move at the places where a reader would look.")
    add("  That is a result about this leakage, not a general assurance:")
    add("  what the grouping cannot see, it cannot have removed.")
    add("")
    add("What this sensitivity does not do")
    add("-" * 70)
    add("")
    add("It does not remove the leakage the audit found; it removes the part")
    add("of it that identifier matching can see. Two entries of one protein")
    add("under different codes, and homologues of any kind, are invisible to")
    add("the grouping, so the component is itself a floor. No identity")
    add("threshold was introduced to widen it, because choosing one with the")
    add("figures in hand would be a new free parameter.")
    add("")
    Path(out_path).write_text("\n".join(l.rstrip() for l in out) + "\n")


def case_set(index, feature, pair):
    bound, free = pair
    rb = score.pick(index[(feature, bound)])
    rf = score.pick(index[(feature, free)])
    return ({r["case"] for r in rb}) & ({r["case"] for r in rf})


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--features", type=Path, nargs="*",
                     default=sorted((score.ROOT / "db5").glob(
                         "features.*.jsonl")))
    ask.add_argument("--states", type=Path,
                     default=HERE / "unbound_states.jsonl")
    ask.add_argument("--primary", type=Path,
                     default=HERE / "db5_increments.tsv.gz")
    ask.add_argument("--components", type=Path,
                     default=HERE / "components_bm55.tsv")
    ask.add_argument("--table", type=Path,
                     default=HERE / "fold_sensitivity.tsv.gz")
    ask.add_argument("--out", type=Path, default=HERE / "fold_sensitivity.txt")
    ask.add_argument("--arm", default="main")
    ask.add_argument("--workers", type=int, default=4)
    ask.add_argument("--reuse", action="store_true")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    group, audit = components(args.components, args.arm)
    global _GROUP
    _GROUP = group
    if not (args.reuse and args.table.exists()):
        if not args.features:
            raise SystemExit(
                f"no feature records under {score.ROOT / 'db5'}; this "
                f"sensitivity refits, so the committed per-side tables are "
                f"not enough on their own")
        states = score.load_states(args.states)
        sides, errors = score.load_sides(args.features, states)
        print(f"{len(sides)} sides, {len(errors)} cases unmeasurable",
              file=sys.stderr)
        score._SIDES = sides
        tasks = [(f, reading, pair) for pair in score.PAIRS
                 for reading in pair for f in score.TESTED]
        with Pool(args.workers) as pool:
            rows = [r for part in pool.imap_unordered(increments, tasks)
                    for r in part]
        rows.sort(key=lambda r: (r["feature"], r["reading"], r["case"],
                                 r["side"]))
        score.write_table(args.table, rows)
        print(f"{len(rows)} per-side increments -> {args.table}",
              file=sys.stderr)
    report(score.by(score.read_table(args.primary)),
           score.by(score.read_table(args.table)), audit, args.out)
    print(f"-> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
