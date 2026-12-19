# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""How much of the bound-free difference the scoring scale could account for.

The released scoring standardises the held-out antigen's columns on that
antigen's own mean and standard deviation, while the weights were fitted on a
scale pooled over the training fold. A single column's area under the curve is
unchanged by a positive affine transform, so the baseline is untouched, but a
two-column combination is not: dividing each column by a different standard
deviation changes the weight each carries relative to the other, and so can
change the ranking the combination produces. The incremental area is a
difference of two such areas and cannot be ruled out on that argument alone.

The size of the effect is therefore measured rather than argued. Both frames
are scored twice from one set of fits: once as released, and once with the
training fold's own mean and standard deviation carried over to the held-out
antigen, which is the scale the weights were fitted on. The fits are identical
between the two, so the comparison isolates the scale and nothing else.
"""
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import featscore                                     # noqa: E402
from episieve.benchmark import roc_auc                             # noqa: E402
from episieve.featscore import _finite, logistic_fit               # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import freetable                                                   # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
OUT = ROOT / "feat" / "freescale_per_antigen.tsv"
RIDGE = 1.0
#: The normal deviate the committed intervals use, to the digits the
#: statistics section fixes, so that an interval here matches one there.
Z = 1.959963985


def _scale(x):
    """The mean and standard deviation ``featscore._standardise`` would take."""
    mu = np.nanmean(x, axis=0)
    sd = np.nanstd(x, axis=0)
    return mu, np.where(sd < 1e-12, 1.0, sd)


def _applied(x, mu, sd):
    return np.nan_to_num((x - mu) / sd, nan=0.0, posinf=0.0, neginf=0.0)


def _areas(cols, y, w_base, w_full, mu, sd, n_base):
    """One antigen's base and full area under a given scale."""
    zb = _applied(cols[:, :n_base], mu[:n_base], sd[:n_base])
    zf = _applied(cols, mu, sd)
    sb = np.column_stack([np.ones(len(zb)), zb]) @ w_base
    sf = np.column_stack([np.ones(len(zf)), zf]) @ w_full
    return roc_auc(sb, y), roc_auc(sf, y)


def both_scales(data, base, extra, *, stratified=True, ridge=RIDGE):
    """Per-antigen base and full areas under each of the two scales.

    The frame selection repeats ``featscore.incremental_auc`` exactly, so that
    the released column of the table below is the released figure and not a
    near miss of it.
    """
    frames = []
    names = list(base) + [extra]
    for d in data:
        sel = d.mask(stratified=stratified)
        if any(n not in d.values for n in names):
            continue
        cols = np.column_stack([d.oriented(n) for n in names])
        keep = sel & _finite(*[cols[:, i] for i in range(cols.shape[1])])
        y = np.asarray(d.epitope, bool)[keep]
        if not y.sum() or not (~y).sum():
            continue
        frames.append((d.antigen, cols[keep], y))
    if len(frames) < 3:
        return []
    n_base = len(base)
    out = []
    for i, (name, cols, y) in enumerate(frames):
        others = [f for j, f in enumerate(frames) if j != i]
        tx = np.vstack([f[1] for f in others])
        ty = np.concatenate([f[2] for f in others]).astype(float)
        w_base = logistic_fit(tx[:, :n_base], ty, ridge=ridge)
        w_full = logistic_fit(tx, ty, ridge=ridge)
        row = {"antigen": name}
        for tag, (mu, sd) in (("own", _scale(cols)), ("train", _scale(tx))):
            row[tag + "_base"], row[tag + "_full"] = _areas(
                cols, y, w_base, w_full, mu, sd, n_base)
        out.append(row)
    return out


def interval(d):
    """The statistics section's estimator with one observation per cluster."""
    d = np.asarray(d, float)
    g = len(d)
    m = float(d.mean())
    se = math.sqrt(float(((d - m) ** 2).sum()) / (g * (g - 1)))
    return m, m - Z * se, m + Z * se, g


def sign_test(d):
    """Exact two-sided sign test on the non-zero paired differences."""
    nz = [x for x in d if x != 0]
    n = len(nz)
    k = min(sum(1 for x in nz if x > 0), sum(1 for x in nz if x < 0))
    tail = sum(Fraction(math.comb(n, i)) for i in range(k + 1)) / Fraction(2) ** n
    return n, min(1.0, float(2 * tail))


def main():
    recs = [r for r in freetable.load() if "bound" in r and "free" in r]
    pairs = []
    for rec in recs:
        bd, fr = freetable.side(rec, "bound"), freetable.side(rec, "free")
        if bd is None or fr is None:
            continue
        if not (freetable.enough(bd) and freetable.enough(fr)):
            continue
        pairs.append((bd, fr))
    print(f"label {freetable.LABEL}   gate {freetable.GATE}   "
          f"feature {freetable.FEATURE}")
    print(f"antigens comparable both ways {len(pairs)}")

    by = {}
    for which, idx in (("bound", 0), ("free", 1)):
        rows = both_scales([p[idx] for p in pairs], [featscore.CONTROL],
                           freetable.FEATURE)
        by[which] = {r["antigen"]: r for r in rows}
    shared = sorted(set(by["bound"]) & set(by["free"]))

    inc = {}
    for tag, label in (("own", "released: the held-out antigen's own scale"),
                       ("train", "the training fold's scale, carried over")):
        print(f"\n=== {label} ===")
        print("  frame   RSA alone   RSA and B   incremental AUC (95% CI)")
        for which in ("bound", "free"):
            b = np.array([by[which][a][tag + "_base"] for a in shared])
            f = np.array([by[which][a][tag + "_full"] for a in shared])
            inc[(tag, which)] = f - b
            m, lo, hi, g = interval(f - b)
            print(f"  {which:>5}      {b.mean():.4f}      {f.mean():.4f}      "
                  f"{m:+.4f} ({lo:+.4f} to {hi:+.4f})  n {g}")
        d = inc[(tag, "bound")] - inc[(tag, "free")]
        m, lo, hi, g = interval(d)
        n_nz, p = sign_test(d)
        print(f"  bound minus free {m:+.4f} ({lo:+.4f} to {hi:+.4f})  n {g}  "
              f"median {float(np.median(d)):+.4f}")
        print(f"  exact sign test on {n_nz} non-zero differences  P {p:.4g}")

    print("\n=== what the scale itself moves ===")
    for which in ("bound", "free"):
        d = inc[("own", which)] - inc[("train", which)]
        print(f"  {which:>5}  mean {d.mean():+.5f}  median "
              f"{float(np.median(d)):+.5f}  largest {np.abs(d).max():.4f}  "
              f"within 0.01 on {int((np.abs(d) <= 0.01).sum())}/{len(d)}")
    shift = (inc[("own", "bound")] - inc[("own", "free")]).mean() - \
            (inc[("train", "bound")] - inc[("train", "free")]).mean()
    print(f"  the paired difference moves by {shift:+.4f} when the scale is "
          f"the training fold's")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w") as fh:
        fh.write("accession\tframe\town_base\town_full\ttrain_base\t"
                 "train_full\n")
        for a in shared:
            for which in ("bound", "free"):
                r = by[which][a]
                fh.write(f"{a}\t{which}\t{r['own_base']:.6f}\t"
                         f"{r['own_full']:.6f}\t{r['train_base']:.6f}\t"
                         f"{r['train_full']:.6f}\n")
    print(f"\nper-antigen rows written to analysis/feat/"
          f"{OUT.name}")


if __name__ == "__main__":
    main()
