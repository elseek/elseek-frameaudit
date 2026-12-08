# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Membrane topology and accessibility zoning.

Propensity scores depend only on local chemistry, so without topology they
nominate peptides in cytoplasmic tails, transmembrane anchors and cleaved
signal peptides. Most catalogue antigens are membrane glycoproteins, so the
reference sequence is partitioned into zones and scoring is restricted to the
ectodomain.

Curated topology is read from UniProtKB where available (see
:func:`from_uniprot`). The fallback heuristic detects segments from
Kyte-Doolittle hydropathy averaged over a 19-residue window: a hydrophobic
segment centred in the N-terminal 40 residues is taken as a signal peptide,
one beginning in the C-terminal portion as the membrane anchor, and anything
C-terminal to the anchor as cytoplasmic.

The heuristic is not a substitute for a dedicated topology predictor. The zone
of every reported epitope, and the source of the assignment, are carried into
the output.

References
----------
Kyte, J. & Doolittle, R.F. (1982) A simple method for displaying the
    hydropathic character of a protein. J. Mol. Biol. 157, 105-132.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np

from . import scales
from .scales import KYTE_DOOLITTLE_HYDROPATHY

# Thresholds were set by profiling the known transmembrane anchors and signal
# peptides of the catalogue antigens (influenza HA, SARS-CoV-2 S, RSV F,
# hMPV F) against a soluble control (SARS-CoV-2 N). At a 19-residue window the
# weakest true anchor reaches +2.03 while the soluble control never exceeds
# +0.82, so +1.9 separates them with margin. Signal peptides are short and are
# smoothed away by a 19-residue window, so they are detected at window 11,
# where the weakest true signal peptide reaches +2.38 against a soluble
# maximum of +1.84.
TM_WINDOW = 19
TM_HYDROPATHY_MIN = 1.9
TM_MIN_LENGTH = 10

SIGNAL_WINDOW = 11
SIGNAL_HYDROPATHY_MIN = 2.2
SIGNAL_MIN_LENGTH = 7
SIGNAL_MAX_CENTRE = 40

# A hydrophobic run only counts as the membrane anchor if it sits in the
# C-terminal tail of the protein. Without this, an internal hydrophobic
# stretch, such as the SARS-CoV-2 fusion peptide, would be read as an anchor
# and everything downstream mislabelled as cytoplasmic.
ANCHOR_MIN_RELATIVE_START = 0.70

# A curated entry transfers its features onto the reference only if it really
# is the same protein. Strain-to-strain variation within one subtype runs to a
# few per cent; a different subtype of the same protein can be below 50 %.
UNIPROT_MIN_IDENTITY = 0.95

ZONES = ("signal", "ectodomain", "buried", "tm", "cytoplasmic", "excluded", "unknown")

# Zones from which no epitope can be presented on the surface of the mature
# virion: the signal peptide is cleaved, the anchor is inside the bilayer, and
# the tail faces the cytoplasm/virion interior. "excluded" is what lies outside
# an ectodomain the user stated explicitly, unlike "unknown", which means only
# that nothing is known and so must not be filtered out.
INACCESSIBLE_ZONES = ("signal", "tm", "cytoplasmic", "excluded")


@dataclass
class Topology:
    """Per-residue zone assignment, 0-based arrays over the reference."""

    zones: List[str]
    hydropathy: np.ndarray
    signal_peptide: Optional[Tuple[int, int]] = None      # 1-based inclusive
    tm_segments: List[Tuple[int, int]] = field(default_factory=list)
    buried_segments: List[Tuple[int, int]] = field(default_factory=list)
    cytoplasmic: Optional[Tuple[int, int]] = None
    source: str = "hydropathy heuristic"
    # Why the curated table was not used, when it was asked for and refused.
    # The distinction the caller needs is between an antigen that has no
    # curated entry and one whose entry exists and could not be read: the
    # first is a limit of the annotation, the second is a degraded run whose
    # candidates can differ from the same run made an hour earlier.
    fallback_reason: Optional[str] = None

    def zone_of(self, start: int, end: int) -> str:
        """Dominant zone over a 1-based inclusive span."""
        span = self.zones[start - 1 : end]
        if not span:
            return "unknown"
        return max(set(span), key=span.count)

    def accessible_mask(self) -> np.ndarray:
        """True where a residue could be displayed on the mature surface.

        ``buried`` counts as accessible: an internal hydrophobic stretch such
        as a fusion peptide is a weak but real antibody target, so it is
        penalised by the hydropathy term during scoring rather than excluded
        outright. Only zones that are physically absent from the surface are
        masked out.
        """
        return np.array([z not in INACCESSIBLE_ZONES for z in self.zones], dtype=bool)

    def summary(self) -> str:
        bits = []
        if self.signal_peptide:
            bits.append(f"signal {self.signal_peptide[0]}-{self.signal_peptide[1]}")
        for a, b in self.buried_segments:
            bits.append(f"buried {a}-{b}")
        for a, b in self.tm_segments:
            bits.append(f"TM anchor {a}-{b}")
        if self.cytoplasmic:
            bits.append(f"cytoplasmic {self.cytoplasmic[0]}-{self.cytoplasmic[1]}")
        return "; ".join(bits) if bits else "no membrane features detected"


def _window_mean(values: np.ndarray, window: int) -> np.ndarray:
    n = len(values)
    if n == 0:
        return values
    half = window // 2
    csum = np.concatenate([[0.0], np.cumsum(values, dtype=float)])
    out = np.empty(n, dtype=float)
    for i in range(n):
        lo, hi = max(0, i - half), min(n, i + half + 1)
        out[i] = (csum[hi] - csum[lo]) / (hi - lo)
    return out


def _hydrophobic_runs(hyd: np.ndarray, threshold: float, min_length: int
                      ) -> List[Tuple[int, int]]:
    """Contiguous runs at or above ``threshold``, as 0-based inclusive pairs."""
    mask = hyd >= threshold
    runs: List[Tuple[int, int]] = []
    start: Optional[int] = None
    for i, flag in enumerate(mask):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            runs.append((start, i - 1))
            start = None
    if start is not None:
        runs.append((start, len(mask) - 1))
    return [(a, b) for a, b in runs if (b - a + 1) >= min_length]


def predict(
    sequence: str,
    *,
    ectodomain: Optional[Tuple[int, int]] = None,
    assume_type1: bool = True,
    source: Optional[str] = None,
) -> Topology:
    """Partition ``sequence`` into topological zones.

    If ``ectodomain`` is given as a 1-based inclusive span, it is taken as
    authoritative and the heuristic is used only to annotate the remainder.
    """
    hyd_raw = np.array(
        [scales.residue_value(KYTE_DOOLITTLE_HYDROPATHY, c) for c in sequence], dtype=float
    )
    hyd = _window_mean(hyd_raw, TM_WINDOW)
    n = len(sequence)
    zones = ["ectodomain"] * n

    if ectodomain is not None:
        lo, hi = ectodomain
        zones = ["excluded"] * n
        for i in range(max(0, lo - 1), min(n, hi)):
            zones[i] = "ectodomain"
        return Topology(zones=zones, hydropathy=hyd,
                        source=source or "user-specified ectodomain")

    # --- signal peptide: short hydrophobic h-region near the N-terminus -----
    signal: Optional[Tuple[int, int]] = None
    hyd_short = _window_mean(hyd_raw, SIGNAL_WINDOW)
    for a, b in _hydrophobic_runs(hyd_short, SIGNAL_HYDROPATHY_MIN, SIGNAL_MIN_LENGTH):
        if (a + b) // 2 < SIGNAL_MAX_CENTRE:
            signal = (1, b + 1)       # cleavage approximated at the h-region end
            break

    # --- hydrophobic segments: anchor vs internal/buried --------------------
    tms: List[Tuple[int, int]] = []
    buried: List[Tuple[int, int]] = []
    for a, b in _hydrophobic_runs(hyd, TM_HYDROPATHY_MIN, TM_MIN_LENGTH):
        if signal and b + 1 <= signal[1]:
            continue                  # already accounted for by the signal peptide
        if a >= ANCHOR_MIN_RELATIVE_START * n:
            tms.append((a + 1, b + 1))
        else:
            buried.append((a + 1, b + 1))

    for a, b in buried:
        for i in range(a - 1, b):
            zones[i] = "buried"
    for a, b in tms:
        for i in range(a - 1, b):
            zones[i] = "tm"

    # --- cytoplasmic tail, C-terminal to the last membrane anchor -----------
    cytoplasmic: Optional[Tuple[int, int]] = None
    if tms and assume_type1:
        last_end = tms[-1][1]         # 1-based inclusive
        if last_end < n:
            cytoplasmic = (last_end + 1, n)
            for i in range(last_end, n):
                zones[i] = "cytoplasmic"

    if signal is not None:
        for i in range(signal[0] - 1, signal[1]):
            zones[i] = "signal"

    return Topology(
        zones=zones, hydropathy=hyd, signal_peptide=signal,
        tm_segments=tms, buried_segments=buried, cytoplasmic=cytoplasmic,
    )


# --- curated topology from UniProtKB -------------------------------------

def from_uniprot(accession: str, sequence: str,
                 cache_dir: Optional[Path] = None,
                 allow_network: bool = True) -> Topology:
    """Build a :class:`Topology` from a UniProtKB feature table.

    UniProt annotates ``Signal``, ``Transmembrane`` and ``Topological domain``
    (Extracellular / Cytoplasmic) features, which together give the orientation
    of a membrane protein directly, so type-I and type-II anchors, and soluble
    proteins, are all handled without an orientation guess.

    The feature coordinates only mean anything against the UniProt sequence, so
    the entry must match ``sequence`` in both length and composition; a mismatch
    raises and the caller falls back to the heuristic.

    Length alone is not a sufficient check. Influenza H1 and H3 haemagglutinins
    are both 565-566 residues yet share only about 44 % of their sequence, so a
    length-only test will silently accept the annotations of the wrong subtype.
    Identity is therefore verified, and feature coordinates are transferred
    through an alignment rather than used as given. Requiring equal length
    would also reject correct entries: the A/Puerto Rico/8/1934 haemagglutinin
    P03452 is 565 residues against a 566-residue reference while being 98.6 %
    identical, so an alignment is needed in both directions.
    """
    from .acquire import uniprot as up  # local import keeps this offline-usable
    from .align import coordinate_map

    entry = up.entry_record(accession, cache_dir=cache_dir,
                            allow_network=allow_network)
    up_seq = entry["sequence"]

    cmap = coordinate_map(sequence, up_seq)
    if cmap.identity < UNIPROT_MIN_IDENTITY:
        raise ValueError(
            f"UniProt {accession} is {cmap.identity:.1%} identical to the reference "
            f"over {cmap.aligned_positions} aligned positions (minimum "
            f"{UNIPROT_MIN_IDENTITY:.0%}); the entry describes a different strain "
            f"or subtype, so its features do not transfer"
        )

    n = len(sequence)
    hyd_raw = np.array(
        [scales.residue_value(KYTE_DOOLITTLE_HYDROPATHY, c) for c in sequence], dtype=float
    )
    hyd = _window_mean(hyd_raw, TM_WINDOW)

    zones = ["unknown"] * n
    signal: Optional[Tuple[int, int]] = None
    tms: List[Tuple[int, int]] = []
    cytoplasmic: Optional[Tuple[int, int]] = None

    def paint(start: int, end: int, zone: str) -> None:
        for i in range(max(0, start - 1), min(n, end)):
            zones[i] = zone

    for feat in entry["features"]:
        mapped = cmap.map_interval(feat["start"], feat["end"])
        if mapped is None:
            continue  # the feature falls in a segment the reference lacks
        start, end = mapped
        kind = feat["kind"]
        desc = feat["description"].lower()
        if kind == "signal":
            signal = (start, end)
            paint(start, end, "signal")
        elif kind in ("transmembrane", "intramembrane"):
            tms.append((start, end))
            paint(start, end, "tm")
        elif kind == "topological domain":
            if "extracellular" in desc or "virion surface" in desc:
                paint(start, end, "ectodomain")
            elif "cytoplasmic" in desc or "intravirion" in desc:
                cytoplasmic = (start, end)
                paint(start, end, "cytoplasmic")
        elif kind == "chain" and not tms:
            # A soluble protein annotated only as a chain: treat as exposed.
            paint(start, end, "ectodomain")

    if all(z == "unknown" for z in zones):
        raise ValueError(f"UniProt {accession} carries no usable topology features")

    return Topology(
        zones=zones, hydropathy=hyd, signal_peptide=signal, tm_segments=tms,
        cytoplasmic=cytoplasmic, source=f"UniProtKB {accession}",
    )


def resolve(
    sequence: str,
    *,
    accession: Optional[str] = None,
    ectodomain: Optional[Tuple[int, int]] = None,
    allow_network: bool = True,
    cache_dir: Optional[Path] = None,
    source: Optional[str] = None,
) -> Topology:
    """Preferred entry point: curated topology where available, else heuristic.

    Order of preference is an explicit ``ectodomain`` span, then the UniProt
    feature table, then the hydropathy heuristic. Whichever is used is recorded
    in ``Topology.source``.
    """
    if ectodomain is not None:
        return predict(sequence, ectodomain=ectodomain, source=source)
    reason = None
    if accession and (allow_network or cache_dir is not None):
        try:
            return from_uniprot(accession, sequence, cache_dir=cache_dir,
                                allow_network=allow_network)
        except Exception as exc:
            reason = f"{accession}: {exc}"
    return replace(predict(sequence), fallback_reason=reason)
