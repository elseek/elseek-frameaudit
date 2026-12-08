# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Per-position conservation statistics in the reference coordinate frame.

An epitope is only broadly useful if it is present across circulating
strains. For every residue of the reference antigen this module reports:

``entropy``       Shannon entropy of the aligned column (bits).
``conservation``  1 - entropy / entropy_max, i.e. 1.0 at an invariant site.
``consensus``     most frequent residue in the column.
``consensus_frac`` frequency of that residue among non-gap observations.
``identity``      fraction of non-gap observations equal to the reference residue.
``gap_frac``      fraction of sequences with a gap at the position.
``variability``   Wu-Kabat variability coefficient.

Entropy is normalised by ``log2(min(20, depth))`` rather than ``log2(20)``, so
that a shallow homologue set is not reported as artificially conserved.

Sequences are weighted by default. Database records are not a random sample of
circulating diversity, and an outbreak cluster submitted thirty times would
otherwise make whatever it carries look invariant. See
:mod:`episieve.weighting`; the effective depth after weighting is reported
alongside the raw count.

References
----------
Shannon, C.E. (1948) A mathematical theory of communication. Bell Syst. Tech.
    J. 27, 379-423.
Wu, T.T. & Kabat, E.A. (1970) An analysis of the sequences of the variable
    regions of Bence Jones proteins and myeloma light chains. J. Exp. Med.
    132, 211-250.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass
from typing import List

import numpy as np

from . import weighting
from .align import Alignment

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass
class ConservationTrack:
    """Per-reference-position conservation arrays, all of equal length."""

    reference_id: str
    reference_seq: str
    depth: int
    effective_depth: float
    weighting: str
    entropy: np.ndarray
    conservation: np.ndarray
    consensus: List[str]
    consensus_frac: np.ndarray
    identity: np.ndarray
    gap_frac: np.ndarray
    variability: np.ndarray
    method: str

    def __len__(self) -> int:
        return len(self.reference_seq)


def _column_stats(column: str, ref_residue: str, depth: int):
    observed = [c for c in column if c in STANDARD_AA]
    n_obs = len(observed)
    gap_frac = 1.0 - (n_obs / depth if depth else 0.0)

    if n_obs == 0:
        return 0.0, 0.0, ref_residue, 0.0, 0.0, gap_frac, 0.0

    counts = Counter(observed)
    freqs = np.array([c / n_obs for c in counts.values()], dtype=float)
    entropy = float(-(freqs * np.log2(freqs)).sum())

    # Normalise against the most entropy this many observations could show.
    max_states = min(20, n_obs)
    entropy_max = math.log2(max_states) if max_states > 1 else 1.0
    conservation = 1.0 - (entropy / entropy_max) if entropy_max else 1.0

    consensus, top_count = counts.most_common(1)[0]
    consensus_frac = top_count / n_obs
    identity = counts.get(ref_residue, 0) / n_obs
    variability = (n_obs * len(counts)) / top_count

    return entropy, conservation, consensus, consensus_frac, identity, gap_frac, variability


def analyse(alignment: Alignment, *, weighted: bool = True) -> ConservationTrack:
    """Compute a :class:`ConservationTrack` from an alignment.

    With ``weighted`` (the default) each sequence is given a Henikoff
    position-based weight, so redundant records count once rather than many
    times. Pass ``weighted=False`` for the plain per-record statistics.
    """
    reference = alignment.reference()
    ref_ungapped = reference.seq.replace("-", "")
    columns = alignment.columns_on_reference()
    depth = alignment.depth

    if weighted:
        sw = weighting.henikoff_weights(columns)
    else:
        sw = weighting.SequenceWeights(np.ones(depth), depth, float(depth), "unweighted")

    n = len(columns)
    entropy = np.zeros(n)
    conservation = np.zeros(n)
    consensus: List[str] = []
    consensus_frac = np.zeros(n)
    identity = np.zeros(n)
    gap_frac = np.zeros(n)
    variability = np.zeros(n)

    for i, col in enumerate(columns):
        ref_res = ref_ungapped[i] if i < len(ref_ungapped) else "X"
        if weighted:
            e, c, cons, cf, idt, _ = weighting.weighted_column_stats(
                col, ref_res, sw.weights)
            observed = [ch for ch in col if ch in STANDARD_AA]
            types = len(set(observed))
            top = max((observed.count(x) for x in set(observed)), default=0)
            var = (len(observed) * types / top) if top else 0.0
            # Gap fraction stays an unweighted count of records. It reports how
            # complete the data are at this position, not how diverse they are,
            # and weighting it would conflate the two.
            gf = 1.0 - (len(observed) / depth) if depth else 0.0
        else:
            e, c, cons, cf, idt, gf, var = _column_stats(col, ref_res, depth)
        entropy[i] = e
        conservation[i] = c
        consensus.append(cons)
        consensus_frac[i] = cf
        identity[i] = idt
        gap_frac[i] = gf
        variability[i] = var

    return ConservationTrack(
        reference_id=reference.id,
        reference_seq=ref_ungapped,
        depth=depth,
        effective_depth=sw.effective_depth,
        weighting=sw.method,
        entropy=entropy,
        conservation=conservation,
        consensus=consensus,
        consensus_frac=consensus_frac,
        identity=identity,
        gap_frac=gap_frac,
        variability=variability,
        method=alignment.method,
    )


def window_mean(values: np.ndarray, window: int) -> np.ndarray:
    """Centred sliding mean with edge truncation (output length == input)."""
    if window <= 1:
        return values.astype(float)
    half = window // 2
    padded = np.pad(values.astype(float), (half, half), mode="edge")
    kernel = np.ones(window) / window
    return np.convolve(padded, kernel, mode="valid")[: len(values)]
