# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Effect size first, then the test, then the correction for eleven of them.

"Indistinguishable from a coin toss" was the wrong way to report these gains
and it was not tested. With a thousand antigens a mean gain of a thousandth
of an AUC is separable from zero, so some of these features do beat chance
and the honest statement is that the effect is too small to matter, not that
it is absent. The two claims need different evidence and both are below: a
mean gain with its interval, which says how much, and a sign test, which says
whether.

The sign test is exact and two-sided, over antigens, on the per-antigen gains
with ties set aside, since an antigen whose gain is exactly zero is evidence
for neither direction. Eleven features are tested against the same base, so
the p values carry a Holm correction across the eleven; Holm rather than
Bonferroni because it is uniformly more powerful and needs no independence
assumption, which these features do not satisfy.

What counts as a small gain is not decided here. An earlier draft called
0.01 of AUC the line, which is a number of our own and settles the question
by assuming it. The scale used instead is external and published: in Rahman
et al. 2016 (doi:10.1074/jbc.M116.729020) the best-discriminating algorithm
and the next best were separated by 0.05 of AUC, "AUC = 0.75 for IUPred-L"
against "Bepipred (AUC = 0.70), the next-best algorithm". That is what one
method beating another looked like in the literature these features come
from, so each gain is also reported as a percentage of it. A feature worth 2%
of the gap between the best and the next best is not a feature a user would
notice.

Correction, written after the fact and not an edit of the paragraph above.
That scale is withdrawn as a standard of the field. Its bibliographic record
is confirmed, but the sentence the two values are quoted from could not be
checked at its source from this environment, and a number used as a standard
of a field has to be. The percentage column stays in the table below, because
it is the committed gain divided by that number and the division is what was
published; the gains, the intervals and the tests stand untouched. What the
sizes are read against instead is this work's own scale, which
`analysis/corrections.txt` prints and which that file keys to every committed
place the withdrawn standard stands.
"""
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve.featscore import binom_two_sided, holm      # noqa: E402

IN = Path(sys.argv[1]) if len(sys.argv) > 1 else \
    Path(__file__).with_name("increment_gains.tsv")
ALPHA = float(os.environ.get("ST_ALPHA", "0.05"))
#: The gap between the best and the next-best algorithm in Rahman et al.
#: 2016, in AUC. An external yardstick, not a threshold of ours.
#:
#: Withdrawn as a standard of the field, with its source unverified, and
#: kept at the value it was published at: the column it produces is a
#: committed figure divided by it, and that division is what the table
#: carried. `analysis/corrections.txt` holds the withdrawal.
YARDSTICK = 0.05

#: What the 'of gap' column may not be used for. The column is each
#: committed figure divided by the withdrawn standard, so it cannot be
#: read without the meaning that was withdrawn; it stays in the
#: repository as published, and this is printed where it is defined so
#: that the next regeneration carries the mark with it.
NOT_OUT = "not for a table outside this repository"


def main():
    gains = defaultdict(list)
    for line in IN.open():
        if line.startswith("feature\t"):
            continue
        f, _ag, _b, _w, g = line.rstrip("\n").split("\t")
        gains[f].append(float(g))

    rows = []
    for f, g in gains.items():
        a = np.asarray(g)
        n = len(a)
        pos = int((a > 0).sum())
        neg = int((a < 0).sum())
        tie = int((a == 0).sum())
        eff = pos + neg
        se = a.std(ddof=1) / math.sqrt(n)
        lo, hi = a.mean() - 1.96 * se, a.mean() + 1.96 * se
        z = ((pos - eff / 2.0) / math.sqrt(eff / 4.0)) if eff else float("nan")
        p = binom_two_sided(pos, eff)
        rows.append({"feature": f, "n": n, "mean": a.mean(),
                     "lo": lo, "hi": hi, "median": float(np.median(a)),
                     "pos": pos, "neg": neg, "tie": tie, "eff": eff,
                     "z": z, "p": p})

    adj = holm([(r["feature"], r["p"]) for r in rows])
    for r, a in zip(rows, adj):
        r["p_holm"] = a
    rows.sort(key=lambda r: -r["mean"])

    print(f"out-of-sample incremental AUC over RSA, completed labels, "
          f"surface stratum")
    print(f"sign test exact and two-sided over antigens, ties excluded; "
          f"Holm correction across {len(rows)} features; alpha {ALPHA}")
    print()
    print(f"  {'feature':20} {'mean gain':>10} {'95% CI':>19} "
          f"{'median':>9} {'of gap':>8} {'+/-/tie':>15} {'z':>7} "
          f"{'p':>10} {'p Holm':>10} {'':>4}")
    for r in rows:
        mark = ""
        if r["p_holm"] < ALPHA:
            mark = "*"
        share = f"{100.0 * r['mean'] / YARDSTICK:+7.1f}%"
        print(f"  {r['feature']:20} {r['mean']:+10.4f} "
              f"[{r['lo']:+.4f},{r['hi']:+.4f}] {r['median']:+9.4f} "
              f"{share:>8} "
              f"{r['pos']:5d}/{r['neg']:4d}/{r['tie']:3d} "
              f"{r['z']:+7.2f} {r['p']:10.2e} {r['p_holm']:10.2e} {mark:>4}")
    print()
    print("  * survives the Holm correction at the stated alpha.")
    print(f"  'of gap' is the mean gain as a percentage of {YARDSTICK:.2f} of "
          f"AUC, the measured distance")
    print("  between the best and the next-best algorithm in Rahman et al. "
          "2016")
    print("  (IUPred-L 0.75 against BepiPred 0.70). It is their scale, not a "
          "threshold of ours.")
    print("  SOURCE UNVERIFIED, AND WITHDRAWN AS A STANDARD. The three lines")
    print("  above are kept as they were published; this is their")
    print("  correction. The bibliographic record is confirmed, but the")
    print("  sentence those two values are quoted from could not be checked")
    print("  at its source from this environment, so the gap taken from them")
    print("  cannot be either. The column stays because it is each gain")
    print("  divided by that number, which is what was published, and the")
    print("  gains and the tests are untouched; what it no longer carries is")
    print("  a meaning outside this work. The scale read instead is internal")
    print("  and is in `analysis/corrections.txt`.")
    print("  KEPT HERE AND NOT CARRIED OUTWARD. The column stays as")
    print("  published and is " + NOT_OUT + ":")
    print("  each entry is a gain divided by the withdrawn standard, so it")
    print("  cannot be read without the meaning that was withdrawn. The")
    print("  gain, the interval and the test beside it are what is carried")
    print("  instead.")
    big = [r for r in rows if abs(r["mean"]) >= YARDSTICK / 2]
    print(f"  features reaching half that gap: "
          f"{len(big)} ({', '.join(r['feature'] for r in big) or 'none'})")
    sig = [r for r in rows if r["p_holm"] < ALPHA]
    print(f"  features whose sign test survives correction: "
          f"{len(sig)} ({', '.join(r['feature'] for r in sig) or 'none'})")
    nom = [r for r in rows if r["p"] < ALPHA and r["p_holm"] >= ALPHA]
    print(f"  nominally significant but not after correction: "
          f"{len(nom)} ({', '.join(r['feature'] for r in nom) or 'none'})")
    ci = [r for r in rows if r["lo"] > 0 or r["hi"] < 0]
    print(f"  features whose 95% CI on the mean excludes zero: "
          f"{len(ci)} ({', '.join(r['feature'] for r in ci) or 'none'})")


if __name__ == "__main__":
    main()
