# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Linear B-cell epitope propensity profiles and region calling.

Five classical, independently published propensity methods are computed as
per-residue profiles over the reference antigen, then combined. Each method is
reported on its own as well as in the combination, so that a candidate can
always be traced back to the evidence that produced it.

======================  =======  =================================================
Profile                 Window   Interpretation
======================  =======  =================================================
``parker``                   7   hydrophilicity; epitopes are typically hydrophilic
``emini``                    6   surface accessibility; threshold 1.0 by construction
``flexibility``           9   backbone flexibility
``kolaskar_tongaonkar``      7   antigenic propensity
``chou_fasman_turn``         7   beta-turn propensity (turns are often exposed)
======================  =======  =================================================

The combined profile is the weighted mean of the robust z-scores of the
individual profiles. Robust standardisation (median / median absolute
deviation) keeps a few extreme windows, such as a transmembrane helix or a
signal peptide, from compressing the rest of the protein.

References
----------
See :mod:`episieve.scales` for the primary reference of each scale.
Emini, E.A. et al. (1985) J. Virol. 55, 836-839 (surface probability formula).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import scales
from .scales import (
    CHOU_FASMAN_TURN,
    EMINI_MEAN_SURFACE_PROB,
    EMINI_SURFACE_PROB,
    VIHINEN_FLEXIBILITY,
    KOLASKAR_TONGAONKAR_ANTIGENICITY,
    KYTE_DOOLITTLE_HYDROPATHY,
    PARKER_HYDROPHILICITY,
)

DEFAULT_WINDOWS: Dict[str, int] = {
    "parker": 7,
    "emini": 6,
    "flexibility": 9,
    "kolaskar_tongaonkar": 7,
    "chou_fasman_turn": 7,
}

DEFAULT_WEIGHTS: Dict[str, float] = {
    "parker": 1.0,
    "emini": 1.0,
    "flexibility": 0.5,
    "kolaskar_tongaonkar": 1.0,
    "chou_fasman_turn": 0.5,
}


@dataclass
class BCellProfiles:
    """Per-residue propensity profiles over a reference antigen."""

    sequence: str
    profiles: Dict[str, np.ndarray]
    z_profiles: Dict[str, np.ndarray]
    thresholds: Dict[str, float]
    combined: np.ndarray
    hydropathy: np.ndarray
    windows: Dict[str, int] = field(default_factory=dict)
    weights: Dict[str, float] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass
class EpitopeRegion:
    """A contiguous candidate linear B-cell epitope, 1-based inclusive."""

    start: int
    end: int
    peptide: str
    combined: float
    scores: Dict[str, float]
    conservation: Optional[float] = None
    identity: Optional[float] = None
    hydropathy: Optional[float] = None
    n_methods_supporting: int = 0
    source: str = "propensity"

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def _values(sequence: str, scale: Dict[str, float]) -> np.ndarray:
    return np.array([scales.residue_value(scale, c) for c in sequence], dtype=float)


def _sliding_mean(values: np.ndarray, window: int) -> np.ndarray:
    """Centred sliding mean; edges use the available (truncated) window so the
    output has the same length as the input."""
    n = len(values)
    if window <= 1 or n == 0:
        return values.astype(float)
    half = window // 2
    out = np.empty(n, dtype=float)
    csum = np.concatenate([[0.0], np.cumsum(values, dtype=float)])
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out[i] = (csum[hi] - csum[lo]) / (hi - lo)
    return out


def emini_surface_probability(sequence: str, window: int = 6) -> np.ndarray:
    """Emini surface probability profile.

    For a window of length *n*, ``Sn = prod(delta_i) / 0.37**n``; values above
    1.0 indicate a greater-than-average chance of surface exposure.
    """
    deltas = _values(sequence, EMINI_SURFACE_PROB)
    n = len(deltas)
    if n == 0:
        return deltas
    half = window // 2
    log_d = np.log(deltas)
    csum = np.concatenate([[0.0], np.cumsum(log_d)])
    out = np.empty(n, dtype=float)
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        k = hi - lo
        out[i] = np.exp((csum[hi] - csum[lo]) - k * np.log(EMINI_MEAN_SURFACE_PROB))
    return out


# Standardised scores are clipped to this many units. A near-degenerate
# profile, such as a low-complexity stretch or a short sequence where only the
# truncated edge windows differ, can otherwise have a vanishing spread and
# produce very large z values that overflow downstream transforms.
_Z_CLIP = 12.0


def _robust_z(values: np.ndarray) -> np.ndarray:
    median = float(np.median(values))
    mad = float(np.median(np.abs(values - median)))
    if mad > 0.0:
        # 1.4826 scales MAD to a standard-deviation equivalent for normal data.
        scale = 1.4826 * mad
    else:
        scale = float(values.std())
        if scale <= 0.0:
            return np.zeros_like(values, dtype=float)
    return np.clip((values - median) / scale, -_Z_CLIP, _Z_CLIP)


def profile(
    sequence: str,
    *,
    windows: Optional[Dict[str, int]] = None,
    weights: Optional[Dict[str, float]] = None,
) -> BCellProfiles:
    """Compute all propensity profiles and their weighted combination."""
    win = {**DEFAULT_WINDOWS, **(windows or {})}
    wt = {**DEFAULT_WEIGHTS, **(weights or {})}

    profiles: Dict[str, np.ndarray] = {
        "parker": _sliding_mean(_values(sequence, PARKER_HYDROPHILICITY), win["parker"]),
        "emini": emini_surface_probability(sequence, win["emini"]),
        "flexibility": _sliding_mean(
            _values(sequence, VIHINEN_FLEXIBILITY), win["flexibility"]
        ),
        "kolaskar_tongaonkar": _sliding_mean(
            _values(sequence, KOLASKAR_TONGAONKAR_ANTIGENICITY), win["kolaskar_tongaonkar"]
        ),
        "chou_fasman_turn": _sliding_mean(
            _values(sequence, CHOU_FASMAN_TURN), win["chou_fasman_turn"]
        ),
    }

    # Method-specific decision thresholds, as used in the source publications:
    # Emini is calibrated so that 1.0 is average exposure; the propensity
    # scales are judged against the mean of the profile over this protein.
    thresholds = {
        "parker": float(profiles["parker"].mean()),
        "emini": 1.0,
        "flexibility": float(profiles["flexibility"].mean()),
        "kolaskar_tongaonkar": float(profiles["kolaskar_tongaonkar"].mean()),
        "chou_fasman_turn": float(profiles["chou_fasman_turn"].mean()),
    }

    total = sum(wt[k] for k in profiles)
    z_profiles: Dict[str, np.ndarray] = {}
    combined = np.zeros(len(sequence), dtype=float)
    for name, values in profiles.items():
        # Emini is multiplicative by construction, so it is standardised on a
        # log scale to keep it commensurate with the additive scales.
        base = np.log(values) if name == "emini" else values
        z_profiles[name] = _robust_z(base)
        combined += wt[name] * z_profiles[name]
    combined /= total if total else 1.0
    # Averaging partially correlated profiles shrinks the spread, so the
    # combination is re-standardised. A threshold on `combined` is then in
    # interpretable units of this protein's own score distribution.
    combined = _robust_z(combined)

    hydropathy = _sliding_mean(_values(sequence, KYTE_DOOLITTLE_HYDROPATHY), 19)

    return BCellProfiles(
        sequence=sequence, profiles=profiles, z_profiles=z_profiles,
        thresholds=thresholds, combined=combined, hydropathy=hydropathy,
        windows=win, weights=wt,
    )


def _runs(mask: np.ndarray, min_len: int, merge_gap: int) -> List[Tuple[int, int]]:
    """Contiguous True runs in ``mask`` as 0-based inclusive index pairs,
    merging runs separated by at most ``merge_gap`` False positions."""
    runs: List[List[int]] = []
    start: Optional[int] = None
    for i, flag in enumerate(mask):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            runs.append([start, i - 1])
            start = None
    if start is not None:
        runs.append([start, len(mask) - 1])

    if merge_gap > 0 and runs:
        merged = [runs[0]]
        for run in runs[1:]:
            if run[0] - merged[-1][1] - 1 <= merge_gap:
                merged[-1][1] = run[1]
            else:
                merged.append(run)
        runs = merged

    return [(a, b) for a, b in runs if (b - a + 1) >= min_len]


def call_regions(
    profiles: BCellProfiles,
    *,
    threshold: float = 0.5,
    percentile: Optional[float] = None,
    min_length: int = 8,
    max_length: int = 30,
    merge_gap: int = 2,
    conservation: Optional[np.ndarray] = None,
    identity: Optional[np.ndarray] = None,
    eligible: Optional[np.ndarray] = None,
) -> List[EpitopeRegion]:
    """Call candidate linear B-cell epitopes from the combined profile.

    ``threshold`` is in robust z units of the (re-standardised) combined
    profile. Supplying ``percentile`` instead selects the cut-off from this
    protein's own score distribution (``percentile=75`` keeps the top quartile
    of residues), which keeps the number of calls stable across antigens of
    very different composition.

    ``eligible`` restricts calling to a boolean mask of positions, and the
    percentile is then taken over those positions alone. Calibrating over the
    whole chain lets an inaccessible region out-compete the accessible one:
    influenza M2 has a short, modestly hydrophilic ectodomain and a long,
    strongly charged cytoplasmic tail, and a whole-protein percentile hides
    M2e completely.

    Regions longer than ``max_length`` are split at their weakest interior
    position so that reported peptides stay synthesisable.
    """
    pool = profiles.combined
    if eligible is not None and eligible.any():
        pool = profiles.combined[eligible]
    if percentile is not None and len(pool):
        # On a short eligible stretch a percentile and a minimum length can
        # be unsatisfiable together: the 75th percentile of a 22-residue
        # ectodomain admits about 6 residues, so no 8-residue region can be
        # called. Relax the cut-off far enough to admit min_length residues.
        # On a full-length chain this has no effect.
        max_percentile = 100.0 * (1.0 - min(1.0, min_length / len(pool)))
        threshold = float(np.percentile(pool, min(percentile, max_percentile)))
    mask = profiles.combined >= threshold
    if eligible is not None:
        mask = mask & eligible
    spans = _runs(mask, min_length, merge_gap)
    spans = _split_long(spans, profiles.combined, max_length, min_length)

    regions: List[EpitopeRegion] = []
    for lo, hi in spans:
        sl = slice(lo, hi + 1)
        per_method = {}
        supporting = 0
        for name, values in profiles.profiles.items():
            m = float(values[sl].mean())
            per_method[name] = m
            if m >= profiles.thresholds[name]:
                supporting += 1
        region = EpitopeRegion(
            start=lo + 1,
            end=hi + 1,
            peptide=profiles.sequence[sl],
            combined=float(profiles.combined[sl].mean()),
            scores=per_method,
            hydropathy=float(profiles.hydropathy[sl].mean()),
            n_methods_supporting=supporting,
        )
        if conservation is not None and len(conservation) >= hi + 1:
            region.conservation = float(conservation[sl].mean())
        if identity is not None and len(identity) >= hi + 1:
            region.identity = float(identity[sl].mean())
        regions.append(region)
    return regions


def call_whole_stretches(
    profiles: BCellProfiles,
    eligible: np.ndarray,
    *,
    min_length: int = 8,
    max_length: int = 30,
    conservation: Optional[np.ndarray] = None,
    identity: Optional[np.ndarray] = None,
) -> List[EpitopeRegion]:
    """Emit each contiguous eligible stretch as a whole-domain candidate.

    Fallback for a short ectodomain with no propensity peak long enough to
    call. Influenza M2 is the typical case: M2e is a broadly protective target
    because it is near-invariant and surface-exposed, not because it scores
    highly on hydrophilicity or flexibility, so a propensity method correctly
    finds no peak. The domain is returned tagged ``whole-ectodomain``, which
    distinguishes it from a propensity call and keeps the antigen available
    for conservation-driven selection.
    """
    spans = _runs(eligible.astype(bool), min_length, 0)
    spans = _split_long(spans, profiles.combined, max_length, min_length)

    regions: List[EpitopeRegion] = []
    for lo, hi in spans:
        sl = slice(lo, hi + 1)
        per_method = {}
        supporting = 0
        for name, values in profiles.profiles.items():
            m = float(values[sl].mean())
            per_method[name] = m
            if m >= profiles.thresholds[name]:
                supporting += 1
        region = EpitopeRegion(
            start=lo + 1, end=hi + 1, peptide=profiles.sequence[sl],
            combined=float(profiles.combined[sl].mean()), scores=per_method,
            hydropathy=float(profiles.hydropathy[sl].mean()),
            n_methods_supporting=supporting, source="whole-ectodomain",
        )
        if conservation is not None and len(conservation) >= hi + 1:
            region.conservation = float(conservation[sl].mean())
        if identity is not None and len(identity) >= hi + 1:
            region.identity = float(identity[sl].mean())
        regions.append(region)
    return regions


def _split_long(
    spans: Sequence[Tuple[int, int]], combined: np.ndarray, max_length: int, min_length: int
) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    queue = list(spans)
    while queue:
        lo, hi = queue.pop(0)
        if hi - lo + 1 <= max_length:
            out.append((lo, hi))
            continue
        # Split at the weakest interior position that leaves both halves valid.
        inner_lo, inner_hi = lo + min_length, hi - min_length
        if inner_hi <= inner_lo:
            out.append((lo, lo + max_length - 1))
            continue
        cut = int(np.argmin(combined[inner_lo : inner_hi + 1])) + inner_lo
        queue.insert(0, (cut + 1, hi))
        queue.insert(0, (lo, cut))
    return sorted(out)
