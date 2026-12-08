# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Sequence weighting and temporal stratification for conservation estimates.

Counting aligned sequences equally treats a database as a sample of circulating
diversity, which it is not. Outbreak clusters, repeated submissions of the same
strain and surveillance effort concentrated on a few lineages all inflate the
apparent conservation of whatever those sequences happen to carry. Two
corrections are applied here.

Position-based sequence weighting. Henikoff & Henikoff (1994) give each sequence
a weight derived from how rare its residues are within their own columns, so a
block of near-identical records contributes roughly as much as one
representative. Entropy is then computed from weighted frequencies, and the
normalising depth is the Kish effective sample size rather than the raw count,
so a set of thirty sequences that really contains three distinct lineages is
not reported with the confidence of thirty.

Temporal stratification. Conservation averaged over all time hides antigenic
drift: a site can be invariant within every season and still have changed
between them. Collection dates are read from the GenBank source feature and
sequences split into cohorts, which makes two separate questions answerable:
whether a site is conserved among co-circulating strains, and whether it has
been stable across years. An epitope that scores well on the first and badly on
the second is a seasonal target, not a broad one.

References
----------
Henikoff, S. & Henikoff, J.G. (1994) Position-based sequence weights. J. Mol.
    Biol. 243, 574-578.
Kish, L. (1965) Survey Sampling. Wiley, New York.
Altschul, S.F. et al. (1997) Gapped BLAST and PSI-BLAST. Nucleic Acids Res. 25,
    3389-3402. (Position-based weighting in practice.)
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

_YEAR = re.compile(r"(19|20)\d{2}")


@dataclass
class SequenceWeights:
    """Per-sequence weights and the effective depth they imply."""

    weights: np.ndarray
    raw_depth: int
    effective_depth: float
    method: str

    @property
    def redundancy(self) -> float:
        """How much the set collapses once redundancy is discounted."""
        return (self.raw_depth / self.effective_depth) if self.effective_depth else 1.0

    def summary(self) -> str:
        return (f"{self.raw_depth} sequence(s), effective depth "
                f"{self.effective_depth:.1f} ({self.method}; "
                f"redundancy {self.redundancy:.1f}x)")


def henikoff_weights(columns: Sequence[str]) -> SequenceWeights:
    """Position-based sequence weights (Henikoff & Henikoff 1994).

    ``columns[i]`` holds the residue of every sequence at reference position
    ``i + 1``. At a column with ``r`` distinct residue types, a sequence
    carrying a type seen ``n`` times receives ``1 / (r * n)``; the weights are
    summed over columns and scaled to a mean of one. Columns that are invariant
    carry no information about redundancy and contribute equally to every
    sequence, which is the intended behaviour: it is the variable columns that
    separate lineages.
    """
    if not columns:
        return SequenceWeights(np.zeros(0), 0, 0.0, "no columns")
    depth = len(columns[0])
    if depth == 0:
        return SequenceWeights(np.zeros(0), 0, 0.0, "no sequences")

    acc = np.zeros(depth, dtype=float)
    used = 0
    for col in columns:
        if len(col) != depth:
            continue
        counts: Dict[str, int] = {}
        for ch in col:
            if ch in STANDARD_AA:
                counts[ch] = counts.get(ch, 0) + 1
        r = len(counts)
        if r == 0:
            continue
        used += 1
        for k, ch in enumerate(col):
            n = counts.get(ch)
            if n:
                acc[k] += 1.0 / (r * n)

    if used == 0 or acc.sum() <= 0:
        w = np.ones(depth)
        return SequenceWeights(w, depth, float(depth), "uniform (no usable column)")

    w = acc / acc.mean()
    eff = float(w.sum() ** 2 / np.square(w).sum())
    return SequenceWeights(w, depth, eff, "Henikoff position-based")


def weighted_column_stats(column: str, ref_residue: str,
                          weights: np.ndarray) -> Tuple[float, float, str, float, float, float]:
    """Weighted entropy, conservation, consensus, consensus fraction, identity,
    gap fraction for one aligned column.

    Entropy is normalised by ``log2(min(20, N_eff))`` where ``N_eff`` is the
    Kish effective sample size of the non-gap weights, which is the weighted
    analogue of the observation-count normalisation used for unweighted data.
    """
    mass: Dict[str, float] = {}
    total = 0.0
    all_mass = float(weights[:len(column)].sum()) if len(weights) else 0.0
    for ch, wt in zip(column, weights):
        if ch in STANDARD_AA:
            mass[ch] = mass.get(ch, 0.0) + float(wt)
            total += float(wt)
    gap_frac = 1.0 - (total / all_mass) if all_mass > 0 else 0.0
    if total <= 0.0:
        return 0.0, 0.0, ref_residue, 0.0, 0.0, gap_frac

    obs = np.array([weights[i] for i, ch in enumerate(column)
                    if i < len(weights) and ch in STANDARD_AA], dtype=float)
    n_eff = float(obs.sum() ** 2 / np.square(obs).sum()) if len(obs) else 0.0

    freqs = np.array([m / total for m in mass.values()], dtype=float)
    entropy = float(-(freqs * np.log2(freqs)).sum())
    states = min(20.0, max(n_eff, 1.0))
    entropy_max = np.log2(states) if states > 1 else 1.0
    conservation = 1.0 - (entropy / entropy_max) if entropy_max else 1.0

    consensus = max(mass, key=lambda k: mass[k])
    consensus_frac = mass[consensus] / total
    identity = mass.get(ref_residue, 0.0) / total
    return (entropy, float(np.clip(conservation, 0.0, 1.0)), consensus,
            consensus_frac, identity, gap_frac)


@dataclass
class Cohort:
    """One temporal slice of the homologue set."""

    label: str
    indices: List[int]
    years: List[int] = field(default_factory=list)

    @property
    def span(self) -> str:
        return f"{min(self.years)}-{max(self.years)}" if self.years else "unknown"

    def __len__(self) -> int:
        return len(self.indices)


MIN_PLAUSIBLE_YEAR = 1918   # the first influenza pandemic with isolates on record


def parse_year(text: Optional[str], *, max_year: Optional[int] = None) -> Optional[int]:
    """Pull a plausible four-digit year out of a collection-date string.

    Candidates outside ``MIN_PLAUSIBLE_YEAR`` to ``max_year`` are rejected
    rather than returned, because a stray number parsed as a year puts a strain
    in the wrong cohort and the resulting drift estimate is then meaningless.
    """
    if not text:
        return None
    if max_year is None:
        from datetime import date
        max_year = date.today().year + 1
    for m in _YEAR.finditer(text):
        y = int(m.group(0))
        if MIN_PLAUSIBLE_YEAR <= y <= max_year:
            return y
    return None


def split_by_year(years: Sequence[Optional[int]], *, recent_span: int = 5,
                  min_cohort: int = 5) -> List[Cohort]:
    """Divide sequences into a recent cohort and a historical one.

    The boundary is placed ``recent_span`` years before the newest collection
    date present, rather than at a fixed calendar year, so the split follows the
    data. Both cohorts must reach ``min_cohort`` members or no split is made:
    comparing a handful of sequences with a large set would attribute sampling
    noise to drift.
    """
    known = [(i, y) for i, y in enumerate(years) if y]
    if len(known) < 2 * min_cohort:
        return []
    newest = max(y for _, y in known)
    cut = newest - recent_span
    recent = [i for i, y in known if y > cut]
    older = [i for i, y in known if y <= cut]
    if len(recent) < min_cohort or len(older) < min_cohort:
        return []
    return [
        Cohort(f"recent (>{cut})", recent, [y for _, y in known if y > cut]),
        Cohort(f"historical (<={cut})", older, [y for _, y in known if y <= cut]),
    ]


def cohort_conservation(columns: Sequence[str], cohort: Cohort) -> np.ndarray:
    """Per-position conservation using only one cohort's sequences."""
    sub = ["".join(col[i] for i in cohort.indices if i < len(col)) for col in columns]
    weights = henikoff_weights(sub).weights
    out = np.zeros(len(columns))
    for p, col in enumerate(sub):
        _, cons, _, _, _, _ = weighted_column_stats(col, col[0] if col else "X", weights)
        out[p] = cons
    return out


def drift(recent: np.ndarray, historical: np.ndarray) -> np.ndarray:
    """Per-position loss of conservation in recent strains.

    Positive values mark positions that were stable historically and are not
    any longer, which is the signature of a site under escape pressure. The
    sign convention keeps it readable as a penalty.
    """
    n = min(len(recent), len(historical))
    return np.clip(historical[:n] - recent[:n], -1.0, 1.0)
