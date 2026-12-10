# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Score the features published predictors are built from, not the predictors.

Blythe and Flower (doi:10.1110/ps.041059505) assessed 484 amino acid
propensity scales rather than the methods built on them, and the negative
result has outlived the tools that were current when they wrote. This module
is the structural counterpart: each feature is computed on the antigen's own
coordinates and asked, per antigen, whether it separates epitope residues from
the rest of the accessible surface.

Three things are deliberately not done here.

Nothing is fitted to decide a single feature's value. A feature carries a
direction stated in advance from its source paper, so a feature that ranks
epitopes below the rest is reported below 0.5 rather than reversed.

A high correlation between two features is not read as them being one
measurement. ``partial_spearman`` and the stratified AUC ask whether anything
survives once the first is controlled for, and ``incremental_auc`` asks
whether a fitted combination beats the first alone. Only when all three come
back near zero is the redundancy established.

Where a combination is fitted, it is fitted without the antigen it is scored
on. Fitting and scoring on the same antigen would report the fit, not the
feature.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .benchmark import average_precision, roc_auc, stratified_roc_auc
from .calibrate import rankdata, spearman

#: Where each feature comes from: the paper that introduced it to antigenicity
#: and the predictor that carries it. Sources are stated here so that a feature
#: cannot be added without one.
SOURCES: Dict[str, Tuple[str, str]] = {
    "rsa": ("10.1073/pnas.83.2.226", "10.1371/journal.pcbi.1002829"),
    "ellipsoid_pi": ("10.1002/j.1460-2075.1986.tb04226.x",
                     "10.1186/1471-2105-9-514"),
    "cx": ("10.1093/bioinformatics/18.7.980", ""),
    "hse_up": ("10.1002/prot.20379", "10.1093/bioinformatics/btn199"),
    "hse_down": ("10.1002/prot.20379", "10.1093/bioinformatics/btn199"),
    "hse_discotope2": ("10.1002/prot.20379",
                       "10.1371/journal.pcbi.1002829"),
    "bfactor": ("10.1038/311123a0", ""),
    # The same quantity standardised within the chain, which is the only form
    # in which two entries' B columns are comparable: the absolute scale
    # depends on the refinement program and the overall temperature factor.
    "bfactor_z": ("10.1038/311123a0", ""),
    "conservation": ("", "10.1186/1471-2105-11-381"),
    # The sequence propensities, carried here because the question is whether
    # a structural feature beats them and that needs them in the same table.
    # Blythe and Flower assessed 484 scales of this kind and found none of them
    # useful (doi:10.1110/ps.041059505); the second field is left empty because
    # no one predictor owns them.
    "parker": ("10.1021/bi00367a013", ""),
    "emini": ("10.1128/jvi.55.3.836-839.1985", ""),
    "flexibility": ("10.1002/prot.340190207", ""),
    "kolaskar_tongaonkar": ("10.1016/0014-5793(90)80535-q", ""),
    "chou_fasman_turn": ("10.1002/9780470122921.ch2", ""),
    # The three published predictors of `docs/rescore_design.md`. Each is a
    # whole method rather than a feature, so the paper that introduced it and
    # the predictor that carries it are one and the same.
    "scannet": ("10.1038/s41592-022-01490-7",
                "10.1038/s41592-022-01490-7"),
    "graphppis": ("10.1093/bioinformatics/btab643",
                  "10.1093/bioinformatics/btab643"),
    "equippis": ("10.1371/journal.pcbi.1011435",
                 "10.1371/journal.pcbi.1011435"),
}

#: +1 where the source paper's claim is that epitope residues score higher,
#: -1 where it is that they score lower. Fixed in advance so that a feature
#: pointing the wrong way is reported pointing the wrong way.
DIRECTION: Dict[str, int] = {
    "rsa": +1,
    "ellipsoid_pi": +1,
    "cx": +1,
    "hse_up": -1,          # a buried residue has more neighbours above it
    "hse_down": -1,
    "hse_discotope2": +1,  # already negated in its published combination
    "bfactor": +1,         # Westhof: mobile segments carry determinants
    "bfactor_z": +1,
    "conservation": 0,     # no direction is claimed either way
    "parker": +1,          # hydrophilic stretches carry determinants
    "emini": +1,
    "flexibility": +1,
    "kolaskar_tongaonkar": +1,
    "chou_fasman_turn": +1,
    # The three published predictors of `docs/rescore_design.md`. Each claims
    # that a higher value means more binding-site-like, so each is +1, and the
    # three sit here rather than arriving by default because the design fixes
    # them before any of their scores is read.
    "scannet": +1,
    "graphppis": +1,
    "equippis": +1,
}

#: The four surface measures, as one list, so that none can be left out of a
#: comparison by accident. RSA belongs here as much as the other three: it is
#: the measure the published predictors lean on hardest, and a correlation
#: matrix without it would compare the newcomers to each other while leaving
#: out the incumbent.
SURFACE_FEATURES: Tuple[str, ...] = ("rsa", "ellipsoid_pi", "cx",
                                     "hse_discotope2")

#: The feature every other surface measure is controlled against. RSA, because
#: it is the one already in use and the question a reader has is whether a new
#: measure adds to it, not whether it correlates with it.
CONTROL = "rsa"

#: Number of strata the conditional analyses cut a covariate into.
STRATA = 10


def binom_two_sided(k: int, n: int) -> float:
    """Exact two-sided binomial p against p=0.5, by the method of small
    likelihoods: every outcome at most as likely as the observed one.

    Exact rather than normal-approximate because the counts here run from a
    dozen cases to a few hundred, and because the sign test is the only
    statement made about whether a gain exists at all.
    """
    if n == 0:
        return float("nan")
    obs = math.comb(n, k)
    total = 0
    for i in range(n + 1):
        c = math.comb(n, i)
        if c <= obs:
            total += c
    # Fraction, not a float division: 2**1051 overflows a double and the
    # p values of interest here are far below what that loses.
    return min(1.0, float(Fraction(total, 2 ** n)))


def holm(pairs: Sequence[Tuple[str, float]]) -> List[float]:
    """Holm-Bonferroni adjusted p values, order preserved on return.

    Holm rather than Bonferroni because it is uniformly more powerful and
    assumes no independence, which a set of features read off one coordinate
    model does not satisfy.
    """
    order = sorted(range(len(pairs)), key=lambda i: pairs[i][1])
    m = len(pairs)
    adj = [0.0] * m
    running = 0.0
    for rank, i in enumerate(order):
        a = min(1.0, (m - rank) * pairs[i][1])
        running = max(running, a)
        adj[i] = running
    return adj


def cluster_mean(values: Sequence[float], clusters: Sequence,
                 *, z: float = 1.959963985) -> Dict[str, float]:
    """Mean of ``values`` with a cluster-robust standard error.

    The sandwich estimator for an intercept-only weighted regression, each
    observation weighted by the reciprocal of its cluster's size, so that a
    cluster contributing two observations does not count twice. With that
    weighting the sandwich reduces to the sample variance of the cluster
    means, which is the form a reader can check by hand, and the small-sample
    factor G/(G-1) is the usual one for a cluster count this size.

    Clustering is on the case, because the two sides of one docking case share
    a bound complex and a label set and are not independent observations.
    """
    v = np.asarray(values, dtype=float)
    keep = np.isfinite(v)
    v, c = v[keep], [k for k, ok in zip(clusters, keep) if ok]
    if not len(v):
        return {"mean": float("nan"), "se": float("nan"),
                "lo": float("nan"), "hi": float("nan"), "n": 0, "clusters": 0}
    groups: Dict[object, List[float]] = {}
    for key, value in zip(c, v):
        groups.setdefault(key, []).append(float(value))
    means = np.array([float(np.mean(g)) for g in groups.values()])
    g = len(means)
    mu = float(means.mean())
    if g < 2:
        return {"mean": mu, "se": float("nan"), "lo": float("nan"),
                "hi": float("nan"), "n": int(len(v)), "clusters": g}
    resid = means - mu
    var = float((resid ** 2).sum()) / (g * (g - 1))
    se = float(np.sqrt(var))
    return {"mean": mu, "se": se, "lo": mu - z * se, "hi": mu + z * se,
            "n": int(len(v)), "clusters": g}


def deciles(values: Sequence[float], bins: int = STRATA) -> np.ndarray:
    """Stratum index per residue, by quantiles of ``values``.

    Quantiles rather than equal-width bins, so that a chain whose residues are
    mostly buried still contributes strata that both classes can occupy.
    Residues with a missing value go to their own stratum, which contributes
    nothing to a within-stratum comparison and is not silently merged with the
    lowest bin.
    """
    v = np.asarray(values, dtype=float)
    out = np.full(len(v), -1, dtype=int)
    ok = np.isfinite(v)
    if ok.sum() < 2:
        return out
    edges = np.quantile(v[ok], np.linspace(0.0, 1.0, bins + 1)[1:-1])
    out[ok] = np.searchsorted(edges, v[ok], side="right")
    return out


def partial_spearman(x: Sequence[float], y: Sequence[float],
                     given: Sequence[float]) -> float:
    """Spearman correlation of ``x`` and ``y`` with ``given`` partialled out.

    Computed on ranks, so it is the rank-based partial correlation rather than
    a residual from a fitted curve: the three pairwise rank correlations are
    combined in the usual way. NaN where any pair has no spread, or where the
    controlled variable explains one of them completely.
    """
    rxy = spearman(x, y)
    rxz = spearman(x, given)
    ryz = spearman(y, given)
    if not all(np.isfinite([rxy, rxz, ryz])):
        return float("nan")
    den = float(np.sqrt((1.0 - rxz ** 2) * (1.0 - ryz ** 2)))
    if den < 1e-12:
        return float("nan")
    return float((rxy - rxz * ryz) / den)


def _standardise(x: np.ndarray) -> np.ndarray:
    mu = np.nanmean(x, axis=0)
    sd = np.nanstd(x, axis=0)
    sd = np.where(sd < 1e-12, 1.0, sd)
    out = (x - mu) / sd
    return np.nan_to_num(out, nan=0.0, posinf=0.0, neginf=0.0)


def logistic_fit(x: np.ndarray, y: np.ndarray, *, ridge: float = 1.0,
                 steps: int = 60) -> np.ndarray:
    """Weights of a ridge-penalised logistic fit, by Newton's method.

    A fitted combination is needed to ask whether a second feature adds to a
    first; the fit itself is not a result and is never reported. The ridge term
    keeps the fit defined when two features are nearly collinear, which is the
    case this module exists to detect, and Newton's method is used because the
    designs here have at most a handful of columns.
    """
    x = np.column_stack([np.ones(len(x)), _standardise(np.asarray(x, float))])
    y = np.asarray(y, dtype=float)
    w = np.zeros(x.shape[1])
    penalty = np.eye(x.shape[1]) * ridge
    penalty[0, 0] = 0.0                     # the intercept is not penalised
    for _ in range(steps):
        p = 1.0 / (1.0 + np.exp(-np.clip(x @ w, -30, 30)))
        grad = x.T @ (y - p) - penalty @ w
        weights = np.maximum(p * (1.0 - p), 1e-6)
        hess = -(x.T * weights) @ x - penalty
        try:
            step = np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            break
        w = w - step
        if np.max(np.abs(step)) < 1e-8:
            break
    return w


def logistic_score(x: np.ndarray, w: np.ndarray) -> np.ndarray:
    x = np.column_stack([np.ones(len(x)), _standardise(np.asarray(x, float))])
    return x @ w


@dataclass
class AntigenFeatures:
    """One antigen chain's feature values and its labels.

    ``values`` holds one array per feature, all of the same length and in the
    chain's own residue order. ``epitope`` is the label being scored and
    ``surface`` says which residues are on the accessible surface, which is the
    stratification the 2x2 design turns on.
    """

    antigen: str
    pdb_id: str
    chain: str
    values: Dict[str, np.ndarray] = field(default_factory=dict)
    epitope: np.ndarray = field(default_factory=lambda: np.zeros(0, bool))
    surface: np.ndarray = field(default_factory=lambda: np.zeros(0, bool))
    source: str = "complex"

    def __post_init__(self) -> None:
        n = len(self.epitope)
        for name, v in self.values.items():
            if len(v) != n:
                raise ValueError(
                    f"{self.antigen}: {name} has {len(v)} values for "
                    f"{n} residues")

    def oriented(self, name: str) -> np.ndarray:
        """The feature with its published direction applied.

        A feature whose source claims epitope residues score lower is negated
        here, once, so every AUC in the table is read the same way. A feature
        with no claimed direction is left alone.
        """
        sign = DIRECTION.get(name, 0) or 1
        return np.asarray(self.values[name], dtype=float) * sign

    def mask(self, *, stratified: bool) -> np.ndarray:
        """Which residues enter the comparison."""
        return self.surface if stratified else np.ones(len(self.epitope), bool)


@dataclass
class Scored:
    """One feature on one antigen, in one cell of the design."""

    antigen: str
    feature: str
    auc: float
    auc_pr: float
    n_positive: int
    n_negative: int
    conditional_auc: float = float("nan")
    conditional_strata: int = 0
    partial_rho: float = float("nan")


def _finite(*arrays: np.ndarray) -> np.ndarray:
    keep = np.ones(len(arrays[0]), dtype=bool)
    for a in arrays:
        keep &= np.isfinite(np.asarray(a, dtype=float))
    return keep


def score_feature(data: AntigenFeatures, feature: str, *,
                   stratified: bool, control: Optional[str] = None) -> Scored:
    """Score one feature on one antigen, optionally controlling for another.

    ``control`` is the feature to hold constant, normally ``rsa``: the AUC is
    then computed within deciles of it and pooled, and a rank partial
    correlation is reported beside it. Both answer the same question in
    different ways, and reporting one without the other would let a reader take
    a single statistic's quirk for a result.
    """
    sel = data.mask(stratified=stratified)
    x = data.oriented(feature)
    y = np.asarray(data.epitope, dtype=bool)
    keep = sel & _finite(x)
    x, y = x[keep], y[keep]
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        return Scored(data.antigen, feature, float("nan"), float("nan"),
                      n_pos, n_neg)

    out = Scored(antigen=data.antigen, feature=feature,
                 auc=roc_auc(x, y), auc_pr=average_precision(x, y),
                 n_positive=n_pos, n_negative=n_neg)
    if control and control != feature and control in data.values:
        z = np.asarray(data.values[control], dtype=float)
        keep2 = sel & _finite(data.oriented(feature), z)
        xc = data.oriented(feature)[keep2]
        yc = np.asarray(data.epitope, bool)[keep2]
        zc = z[keep2]
        if yc.sum() and (~yc).sum():
            auc, used = stratified_roc_auc(xc, yc, deciles(zc))
            out.conditional_auc = auc
            out.conditional_strata = used
            out.partial_rho = partial_spearman(xc, yc.astype(float), zc)
    return out


def incremental_auc(data: Sequence[AntigenFeatures], base: Sequence[str],
                    extra: str, *, stratified: bool,
                    ridge: float = 1.0) -> List[Tuple[str, float, float]]:
    """Per-antigen AUC of ``base`` alone and of ``base`` plus ``extra``.

    Each antigen is scored by a combination fitted on every other antigen, so
    the gain is a gain out of sample. A correlation between two features says
    nothing about whether the second adds anything; this does, and it is the
    statistic that decides whether they are one measurement.
    """
    frames = []
    for d in data:
        sel = d.mask(stratified=stratified)
        names = list(base) + [extra]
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

    out: List[Tuple[str, float, float]] = []
    for i, (name, cols, y) in enumerate(frames):
        others = [f for j, f in enumerate(frames) if j != i]
        tx = np.vstack([f[1] for f in others])
        ty = np.concatenate([f[2] for f in others]).astype(float)
        n_base = len(base)
        w_base = logistic_fit(tx[:, :n_base], ty, ridge=ridge)
        w_full = logistic_fit(tx, ty, ridge=ridge)
        a_base = roc_auc(logistic_score(cols[:, :n_base], w_base), y)
        a_full = roc_auc(logistic_score(cols, w_full), y)
        out.append((name, a_base, a_full))
    return out


def correlation_matrix(data: Sequence[AntigenFeatures],
                       features: Sequence[str] = SURFACE_FEATURES,
                       *, stratified: bool = True
                       ) -> Tuple[np.ndarray, np.ndarray]:
    """Mean and spread of the per-antigen rank correlation between features.

    Averaged over antigens rather than pooled over residues, for the same
    reason the AUC is: a handful of large antigens would otherwise set the
    answer and the between-antigen spread would disappear.
    """
    n = len(features)
    per = np.full((len(data), n, n), np.nan)
    for k, d in enumerate(data):
        sel = d.mask(stratified=stratified)
        for i in range(n):
            for j in range(i, n):
                a, b = features[i], features[j]
                if a not in d.values or b not in d.values:
                    continue
                keep = sel & _finite(d.values[a], d.values[b])
                if keep.sum() < 5:
                    continue
                r = 1.0 if i == j else spearman(
                    np.asarray(d.values[a])[keep],
                    np.asarray(d.values[b])[keep])
                per[k, i, j] = per[k, j, i] = r
    with np.errstate(invalid="ignore"):
        return np.nanmean(per, axis=0), np.nanstd(per, axis=0)


def summarise(scored: Iterable[Scored]) -> Dict[str, Dict[str, float]]:
    """Per-feature mean over antigens, with the spread and the count.

    The mean of per-antigen AUCs, not an AUC over pooled residues. The spread
    is reported because it is the honest measure of how much a feature can be
    relied on for an antigen nobody has scored before, and ``n_antigens`` is
    reported because the features do not all cover the same antigens and a
    mean over different denominators is not a comparison.
    """
    rows: Dict[str, List[Scored]] = {}
    for s in scored:
        rows.setdefault(s.feature, []).append(s)

    out: Dict[str, Dict[str, float]] = {}
    for feature, items in rows.items():
        auc = np.array([s.auc for s in items], dtype=float)
        pr = np.array([s.auc_pr for s in items], dtype=float)
        cond = np.array([s.conditional_auc for s in items], dtype=float)
        rho = np.array([s.partial_rho for s in items], dtype=float)
        ok = np.isfinite(auc)
        if not ok.any():
            continue
        out[feature] = {
            "auc": float(np.nanmean(auc[ok])),
            "auc_sd": float(np.nanstd(auc[ok])),
            "auc_pr": float(np.nanmean(pr[ok])),
            "conditional_auc": float(np.nanmean(cond)) if np.isfinite(cond).any()
                               else float("nan"),
            "partial_rho": float(np.nanmean(rho)) if np.isfinite(rho).any()
                           else float("nan"),
            "n_antigens": int(ok.sum()),
            "n_residues": int(sum(s.n_positive + s.n_negative
                                  for s, k in zip(items, ok) if k)),
            "n_positive": int(sum(s.n_positive for s, k in zip(items, ok) if k)),
        }
    return out
