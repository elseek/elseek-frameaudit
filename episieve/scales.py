# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Amino-acid propensity scales used for linear B-cell epitope prediction.

Each scale is reproduced from the primary literature. Values are keyed by the
20 standard one-letter amino-acid codes. Residues outside this set (``X``,
gaps, ambiguity codes) are handled by the callers, which substitute the scale
mean so that unknown positions neither inflate nor deflate a window score.

Every table below was checked residue by residue against an independent
tabulation: the AAindex release entries PARJ860101, VINM940101, CHOP780203 and
KYTJ820101, and the per-residue tables published in the IEDB B-cell tool
documentation, which is the implementation these scales are benchmarked
against. Two discrepancies were found and corrected, and are recorded at the
tables concerned, because a propensity scale that is silently wrong in three
places cannot be told apart from one that simply does not work.

References
----------
Parker, J.M., Guo, D. & Hodges, R.S. (1986) New hydrophilicity scale derived
    from high-performance liquid chromatography peptide retention data.
    Biochemistry 25, 5425-5432.
Emini, E.A., Hughes, J.V., Perlow, D.S. & Boger, J. (1985) Induction of
    hepatitis A virus-neutralizing antibody by a virus-specific synthetic
    peptide. J. Virol. 55, 836-839.
Vihinen, M., Torkkila, E. & Riikonen, P. (1994) Accuracy of protein
    flexibility predictions. Proteins 19, 141-149.
Kolaskar, A.S. & Tongaonkar, P.C. (1990) A semi-empirical method for
    prediction of antigenic determinants on protein antigens. FEBS Lett.
    276, 172-174.
Chou, P.Y. & Fasman, G.D. (1978) Prediction of the secondary structure of
    proteins from their amino acid sequence. Adv. Enzymol. 47, 45-148.
Kyte, J. & Doolittle, R.F. (1982) A simple method for displaying the
    hydropathic character of a protein. J. Mol. Biol. 157, 105-132.
"""

from __future__ import annotations

from statistics import mean
from typing import Dict

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"

# --- Parker hydrophilicity (Parker et al., 1986) -------------------------
# Higher = more hydrophilic. HPLC-derived retention scale.
PARKER_HYDROPHILICITY: Dict[str, float] = {
    "A": 2.1, "R": 4.2, "N": 7.0, "D": 10.0, "C": 1.4,
    "Q": 6.0, "E": 7.8, "G": 5.7, "H": 2.1, "I": -8.0,
    "L": -9.2, "K": 5.7, "M": -4.2, "F": -9.2, "P": 2.1,
    "S": 6.5, "T": 5.2, "W": -10.0, "Y": -1.9, "V": -3.7,
}

# --- Emini surface accessibility (Emini et al., 1985) --------------------
# Per-residue surface fractional probability (delta_i). The Emini surface
# probability of a hexapeptide is the product of the six delta_i divided by
# (0.37 ** 6); 0.37 is the mean surface fractional probability.
# Asn and Asp were transposed here and Glu carried Arg's value until the table
# was checked against the IEDB tool documentation; the three are corrected.
EMINI_SURFACE_PROB: Dict[str, float] = {
    "A": 0.49, "R": 0.95, "N": 0.78, "D": 0.81, "C": 0.26,
    "Q": 0.84, "E": 0.84, "G": 0.48, "H": 0.66, "I": 0.34,
    "L": 0.40, "K": 0.97, "M": 0.48, "F": 0.42, "P": 0.75,
    "S": 0.65, "T": 0.70, "W": 0.51, "Y": 0.76, "V": 0.36,
}
EMINI_MEAN_SURFACE_PROB = 0.37

# --- Normalised flexibility (Vihinen et al., 1994) -----------------------
# Average normalised crystallographic B-value per residue type, over 92
# refined structures. Higher = more flexible.
#
# This table was labelled Karplus & Schulz (1985) until it was checked. It is
# not theirs: Karplus & Schulz published three scales, one for each number of
# rigid neighbours (AAindex KARP850101-850103, e.g. Ala 1.041 / 0.946 / 0.892),
# and none of them is this. These twenty values are AAindex VINM940101, the
# average scale of Vihinen et al. (1994), which was derived from the
# Karplus-Schulz method on a larger set and supersedes it. The numbers were
# right; the citation was not, and a reader checking the method against
# Naturwissenschaften 72 would have found a different table.
VIHINEN_FLEXIBILITY: Dict[str, float] = {
    "A": 0.984, "R": 1.008, "N": 1.048, "D": 1.068, "C": 0.906,
    "Q": 1.037, "E": 1.094, "G": 1.031, "H": 0.950, "I": 0.927,
    "L": 0.935, "K": 1.102, "M": 0.952, "F": 0.915, "P": 1.049,
    "S": 1.046, "T": 0.997, "W": 0.904, "Y": 0.929, "V": 0.931,
}

# --- Kolaskar-Tongaonkar antigenicity (Kolaskar & Tongaonkar, 1990) ------
# Antigenic propensity (Ap). Residues in antigenic determinants tend to have
# Ap >= the sequence mean.
KOLASKAR_TONGAONKAR_ANTIGENICITY: Dict[str, float] = {
    "A": 1.064, "R": 0.873, "N": 0.776, "D": 0.866, "C": 1.412,
    "Q": 1.015, "E": 0.851, "G": 0.874, "H": 1.105, "I": 1.152,
    "L": 1.250, "K": 0.930, "M": 0.826, "F": 1.091, "P": 1.064,
    "S": 1.012, "T": 0.909, "W": 0.893, "Y": 1.161, "V": 1.383,
}

# --- Chou-Fasman beta-turn propensity (Chou & Fasman, 1978) --------------
# Pt values. Turns are frequently surface-exposed and antigenic.
#
# These agree with the IEDB tool documentation residue for residue. AAindex
# CHOP780203 carries the same twenty numbers under a different assignment
# (Ala 0.74 and Glu 0.95 there, against 0.66 and 0.74 here, with Asn/Asp and
# Gly/Pro exchanged). The assignment kept here is the one in which Asn, Gly
# and Pro are the strongest turn formers and Ile and Val the weakest, which is
# the ordering Chou and Fasman report in the text and the one the benchmark
# comparison in docs/BENCHMARK.md is run against.
CHOU_FASMAN_TURN: Dict[str, float] = {
    "A": 0.66, "R": 0.95, "N": 1.56, "D": 1.46, "C": 1.19,
    "Q": 0.98, "E": 0.74, "G": 1.56, "H": 0.95, "I": 0.47,
    "L": 0.59, "K": 1.01, "M": 0.60, "F": 0.60, "P": 1.52,
    "S": 1.43, "T": 0.96, "W": 0.96, "Y": 1.14, "V": 0.50,
}

# --- Kyte-Doolittle hydropathy (Kyte & Doolittle, 1982) ------------------
# Higher = more hydrophobic. Used to flag transmembrane / buried stretches.
KYTE_DOOLITTLE_HYDROPATHY: Dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

SCALES: Dict[str, Dict[str, float]] = {
    "parker": PARKER_HYDROPHILICITY,
    "emini": EMINI_SURFACE_PROB,
    "flexibility": VIHINEN_FLEXIBILITY,
    "kolaskar_tongaonkar": KOLASKAR_TONGAONKAR_ANTIGENICITY,
    "chou_fasman_turn": CHOU_FASMAN_TURN,
    "kyte_doolittle": KYTE_DOOLITTLE_HYDROPATHY,
}


def scale_mean(scale: Dict[str, float]) -> float:
    """Mean of a scale over the 20 standard residues."""
    return mean(scale[a] for a in AMINO_ACIDS)


def residue_value(scale: Dict[str, float], residue: str) -> float:
    """Scale value for a residue, falling back to the scale mean for anything
    that is not one of the 20 standard amino acids (``X``, ``B``, ``Z``, gaps)."""
    return scale.get(residue.upper(), scale_mean(scale))
