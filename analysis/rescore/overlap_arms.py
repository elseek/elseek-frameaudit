# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The same measurement again, with the antigens a method was fitted on removed.

A published predictor was fitted on structures, and some of those
structures are the bound side of our pairs. The measurement is a
difference taken inside each antigen, bound minus free, so an advantage
that falls on one side only does not cancel: if having been fitted on a
structure helps that structure's score, and the structures it was
fitted on are bound ones, the difference is pushed up.

Whether that is so cannot be settled by argument, so the set is split.
Three rows are written for each method: every antigen, the antigens
whose bound entry the method was fitted on, and those antigens removed.
The last is the row the overlap cannot push, and it is the row a claim
rests on.

Which entries a method was fitted on is read from the method's own
distribution and not from anything written here: ScanNet's B-cell
epitope folds, and GraphPPIS's training set.
"""
import argparse
import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "analysis" / "db5"))

from episieve import featscore                                  # noqa: E402
from score import sign_test                                     # noqa: E402

METHODS = ("scannet", "graphppis")
METHOD_NAME = {"scannet": "ScanNet", "graphppis": "GraphPPIS"}

#: Where each method's own distribution lists what it was fitted on.
FITTED_ON = {
    "scannet": ("datasets/BCE/labels_fold*.txt",
                "the five folds of its own B-cell epitope set"),
    "graphppis": ("Dataset/Train_335.fa", "its training set, Train_335"),
}


def entries_of(pattern, where):
    """Every four-letter entry named in a distribution's own lists."""
    out = set()
    found = sorted(glob.glob(str(Path(where) / pattern)))
    if not found:
        raise SystemExit(f"no file of {where} matches {pattern!r}; the "
                         f"distribution is not where this was told to look")
    for path in found:
        for line in open(path):
            if line.startswith(">"):
                out.add(line[1:].strip().split("_")[0][:4].lower())
    return out, found


def arm(rows):
    """The drop, its interval and its test, on one set of antigens."""
    drop = [-float(r["free_minus_bound"]) for r in rows]
    accession = [r["accession"] for r in rows]
    est = featscore.cluster_mean(drop, accession)
    pos, neg, tie, p = sign_test(drop)
    return {"n_antigens": len(rows),
            "auc_bound": float(np.mean([float(r["auc_bound"]) for r in rows])),
            "auc_free": float(np.mean([float(r["auc_free"]) for r in rows])),
            "drop": est["mean"], "se": est["se"],
            "lo": est["lo"], "hi": est["hi"],
            "dropped": pos, "rose": neg, "tied": tie, "p": p}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rows", default=str(HERE),
                        help="where the per-antigen tables stand")
    parser.add_argument("--scannet", required=True,
                        help="the ScanNet distribution")
    parser.add_argument("--graphppis", required=True,
                        help="the GraphPPIS distribution")
    parser.add_argument("--out", default=str(HERE / "training_overlap.json"))
    args = parser.parse_args()
    where = {"scannet": args.scannet, "graphppis": args.graphppis}

    out = {}
    for method in METHODS:
        pattern, said = FITTED_ON[method]
        fitted, found = entries_of(pattern, where[method])
        path = Path(args.rows) / f"measure_{method}_per_antigen.tsv"
        with path.open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        touched = [r for r in rows if r["bound_pdb"].lower() in fitted]
        free_touched = sum(1 for r in rows
                           if r["free_pdb"].lower() in fitted)
        clean = [r for r in rows if r["bound_pdb"].lower() not in fitted]
        out[method] = {
            "name": METHOD_NAME[method],
            "fitted_on": said,
            "entries_listed": len(fitted),
            "read_from": [Path(f).name for f in found],
            "bound_entries_touched": len(touched),
            "free_entries_touched": free_touched,
            "every": arm(rows),
            "touched": arm(touched) if touched else None,
            "clean": arm(clean) if clean else None,
        }
        print(f"{METHOD_NAME[method]}: fitted on {len(fitted)} entries "
              f"({said}); of our antigens, {len(touched)} carry one on the "
              f"bound side and {free_touched} on the free side")
        for which in ("every", "touched", "clean"):
            got = out[method][which]
            if got is None:
                print(f"  {which:<8} none")
                continue
            print(f"  {which:<8} n={got['n_antigens']:>4}  "
                  f"bound {got['auc_bound']:.4f}  free {got['auc_free']:.4f}  "
                  f"drop {got['drop']:+.4f}  "
                  f"[{got['lo']:+.4f}, {got['hi']:+.4f}]  "
                  f"{got['dropped']:>4}/{got['rose']:>4}/{got['tied']:>3}  "
                  f"p {got['p']:.2e}")
    Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
    print(f"written to {args.out}")


if __name__ == "__main__":
    main()
