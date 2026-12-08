# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Whether a candidate peptide can be made, stored and used.

A peptide can be perfectly conserved, perfectly exposed and still be a bad
reagent. It may deamidate on the shelf, oxidise in the vial, dimerise through
a cysteine whose partner was left behind in the protein, precipitate at the
concentration an assay needs, or carry a motif that binds something it was not
meant to bind. None of that is visible to a conservation or accessibility
calculation, and all of it decides whether an ordered peptide works.

This module reports those properties. It does not fold them into the ranking.
The reason is the same one that keeps the glycan penalty off by default: there
is no label set here against which a developability term could be measured, and
a term with no measured support should not silently reorder candidates. What is
measured instead is whether the candidate set is unusually liable *compared
with the antigen it came from*, which is a question these data can answer.

Chemical liabilities
--------------------
The motif table is taken unchanged from the Liability Antibody Profiler
(Chomicz et al. 2024), which collects the motifs and their severity tiers from
the primary degradation literature and, importantly, reports that about 60 % of
motif hits in clinical-stage antibodies are not modified under pH stress. A
motif is therefore a place to look, not a defect. Severity is reproduced as
published rather than re-weighted here.

Two of the published rules are specific to antibody numbering - a cysteine
missing from, or added to, IMGT positions 23 and 104 - and cannot be carried
over to a viral glycoprotein. They are replaced by a measurement: the
disulfides present in the solved structure are found from the coordinates, and
each cysteine in a candidate is reported as natively paired, natively free, or
unmodelled. A peptide carrying one half of a native disulfide is the risk case,
because the partner stays behind in the protein.

Physical properties
-------------------
Isoelectric point and net charge use the Bjellqvist pKa set as implemented in
Biopython; hydropathy is Kyte-Doolittle; aromaticity is the Lobry-Gautier
definition. A peptide whose net charge is near zero at the pH it will be
handled at is the one that precipitates, so the distance of the isoelectric
point from working pH is reported rather than the point alone.

The instability index of Guruprasad et al. (1990) is deliberately absent: it
was derived from whole proteins and its dipeptide weights are not defined for a
fragment taken out of context.

References
----------
Bjellqvist, B. et al. (1993) The focusing positions of polypeptides in
    immobilized pH gradients can be predicted from their amino acid sequences.
    Electrophoresis 14, 1023-1031.
Chomicz, D. et al. (2024) LAP: Liability Antibody Profiler by sequence and
    structural mapping of natural and therapeutic antibodies. PLoS Comput.
    Biol. 20, e1011881.
Kyte, J. & Doolittle, R.F. (1982) A simple method for displaying the
    hydropathic character of a protein. J. Mol. Biol. 157, 105-132.
Lobry, J.R. & Gautier, C. (1994) Hydrophobicity, expressivity and aromaticity
    are the major trends of amino-acid usage in 999 Escherichia coli chromosome
    -encoded genes. Nucleic Acids Res. 22, 3174-3180.
Lu, X. et al. (2019) Deamidation and isomerization liability analysis of 131
    clinical-stage antibodies. mAbs 11, 45-57.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

# The LAP motif table, reproduced. Each entry is (tag, severity, regex, what).
# The regex is applied to the peptide; a hit is reported with its offset.
LIABILITY_MOTIFS: Tuple[Tuple[str, str, str, str], ...] = (
    ("DeAmdH", "high", r"N[GS]", "Asn deamidation (NG, NS)"),
    ("FragH", "high", r"DP", "Asp-Pro cleavage"),
    ("Isom", "high", r"D[DGHST]", "Asp isomerisation (DD, DG, DH, DS, DT)"),
    ("Ngly", "high", r"N[^P][ST]", "N-linked glycosylation sequon"),
    ("DeAmdM", "medium", r"N[AHNT]", "Asn deamidation, less common (NA, NH, NN, NT)"),
    ("Hydro", "medium", r"NP", "hydrolysis to Asp-Pro"),
    ("FragM", "medium", r"TS", "Thr-Ser cleavage"),
    ("TrpOx", "medium", r"W", "Trp oxidation"),
    ("MetOx", "medium", r"M", "Met oxidation"),
    ("DeAmdL", "low", r"[STK]N", "Asn deamidation, least common (SN, TN, KN)"),
    ("IntBind", "low", r"GPR|RGD|RYD|LDV|DGE|KGD|NGR",
     "integrin-binding motif"),
)

SEVERITY_ORDER = {"high": 3, "medium": 2, "low": 1}

# Kyte-Doolittle hydropathy is positive for these nine residues; a run of them
# is what sticks to a resin during synthesis and to itself afterwards.
HYDROPHOBIC = set("AVILMFWCY")

# pH at which a peptide reagent is normally dissolved and stored. Reported
# against, not assumed: the field is a parameter.
WORKING_PH = 7.4

# A peptide whose isoelectric point lies within this of working pH carries
# little net charge there, which is the condition for precipitation.
PI_MARGIN = 1.0


@dataclass
class Liability:
    """One motif hit in one peptide."""

    tag: str
    severity: str
    offset: int                 # 0-based within the peptide
    position: int               # 1-based in the reference
    match: str
    description: str

    def __str__(self) -> str:
        return f"{self.tag}@{self.position}({self.match})"


@dataclass
class CysteineState:
    """What a cysteine in a candidate does in the native fold."""

    position: int
    state: str                  # "paired", "free", or "unmodelled"
    partner: Optional[int] = None

    def __str__(self) -> str:
        if self.state == "paired":
            return f"C{self.position}-C{self.partner} (partner outside the peptide)" \
                if self.partner is not None else f"C{self.position} paired"
        return f"C{self.position} {self.state}"


@dataclass
class PeptideProfile:
    """Developability of one candidate peptide. Reported, never scored."""

    peptide: str
    start: int
    end: int
    liabilities: List[Liability] = field(default_factory=list)
    cysteines: List[CysteineState] = field(default_factory=list)
    gravy: float = float("nan")
    aromaticity: float = float("nan")
    isoelectric_point: float = float("nan")
    net_charge: float = float("nan")
    molecular_weight: float = float("nan")
    charged_fraction: float = float("nan")
    longest_hydrophobic_run: int = 0
    longest_repeat: int = 0
    n_term: str = ""

    @property
    def n_high(self) -> int:
        return sum(1 for x in self.liabilities if x.severity == "high")

    @property
    def n_medium(self) -> int:
        return sum(1 for x in self.liabilities if x.severity == "medium")

    @property
    def n_low(self) -> int:
        return sum(1 for x in self.liabilities if x.severity == "low")

    @property
    def worst_severity(self) -> str:
        if not self.liabilities:
            return "none"
        return max((x.severity for x in self.liabilities),
                   key=lambda s: SEVERITY_ORDER[s])

    @property
    def unpaired_in_peptide(self) -> List[CysteineState]:
        """Cysteines whose native partner is not inside the peptide."""
        span = set(range(self.start, self.end + 1))
        out = []
        for c in self.cysteines:
            if c.state == "free":
                out.append(c)
            elif c.state == "paired" and (c.partner is None
                                         or c.partner not in span):
                out.append(c)
        return out

    @property
    def near_isoelectric(self) -> bool:
        pi = self.isoelectric_point
        return pi == pi and abs(pi - WORKING_PH) <= PI_MARGIN

    def notes(self) -> List[str]:
        """Human-readable cautions, each one traceable to a measurement."""
        out: List[str] = []
        high = [x for x in self.liabilities if x.severity == "high"]
        if high:
            out.append("high-severity motif(s): "
                       + ", ".join(str(x) for x in high))
        free = self.unpaired_in_peptide
        if free:
            out.append("cysteine without its native partner in the peptide: "
                       + ", ".join(str(c) for c in free))
        if self.near_isoelectric:
            out.append(f"isoelectric point {self.isoelectric_point:.1f} is "
                       f"within {PI_MARGIN:.1f} of pH {WORKING_PH}, so the "
                       "peptide carries little net charge where it will be "
                       "handled")
        if self.longest_hydrophobic_run >= 6:
            out.append(f"{self.longest_hydrophobic_run} consecutive "
                       "hydrophobic residues")
        if self.n_term in ("Q", "E"):
            out.append(f"N-terminal {self.n_term} can cyclise to "
                       "pyroglutamate")
        return out


def find_liabilities(peptide: str, start: int = 1) -> List[Liability]:
    """Every motif hit in a peptide, with overlaps kept.

    Overlapping hits are all reported: NGS carries both an NG and an NS
    liability and a tool that reported one would understate the site. Each
    motif is searched with a lookahead so that consecutive sites are not
    swallowed by a previous match.
    """
    out: List[Liability] = []
    pep = peptide.upper()
    for tag, severity, pattern, what in LIABILITY_MOTIFS:
        for m in re.finditer(f"(?=({pattern}))", pep):
            text = m.group(1)
            out.append(Liability(tag=tag, severity=severity, offset=m.start(),
                                 position=start + m.start(), match=text,
                                 description=what))
    out.sort(key=lambda x: (x.offset, -SEVERITY_ORDER[x.severity], x.tag))
    return out


def _longest_run(peptide: str, alphabet: Optional[Set[str]] = None) -> int:
    best = run = 0
    prev = ""
    for aa in peptide:
        if alphabet is not None:
            run = run + 1 if aa in alphabet else 0
        else:
            run = run + 1 if aa == prev else 1
            prev = aa
        best = max(best, run)
    return best


def _physico(peptide: str) -> Dict[str, float]:
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    clean = "".join(c for c in peptide.upper() if c.isalpha() and c != "X")
    if not clean:
        return {}
    pa = ProteinAnalysis(clean)
    charged = sum(clean.count(c) for c in "DEKRH") / len(clean)
    try:
        mw = float(pa.molecular_weight())
    except (ValueError, KeyError):
        mw = float("nan")
    return {
        "gravy": float(pa.gravy()),
        "aromaticity": float(pa.aromaticity()),
        "isoelectric_point": float(pa.isoelectric_point()),
        "net_charge": float(pa.charge_at_pH(WORKING_PH)),
        "molecular_weight": mw,
        "charged_fraction": charged,
    }


def profile_peptide(peptide: str, start: int, end: int, *,
                    ss_pairs: Optional[Set[frozenset]] = None,
                    modelled: Optional[np.ndarray] = None) -> PeptideProfile:
    """Developability of one peptide, with native disulfides if known."""
    prof = PeptideProfile(peptide=peptide.upper(), start=start, end=end)
    prof.liabilities = find_liabilities(peptide, start=start)
    for key, value in _physico(peptide).items():
        setattr(prof, key, value)
    prof.longest_hydrophobic_run = _longest_run(prof.peptide, HYDROPHOBIC)
    prof.longest_repeat = _longest_run(prof.peptide)
    prof.n_term = prof.peptide[:1]

    partner: Dict[int, int] = {}
    for pair in (ss_pairs or ()):
        a, b = sorted(pair)
        partner[a] = b
        partner[b] = a
    for offset, aa in enumerate(prof.peptide):
        if aa != "C":
            continue
        pos = start + offset
        if pos in partner:
            prof.cysteines.append(
                CysteineState(position=pos, state="paired",
                              partner=partner[pos]))
        elif modelled is not None and 1 <= pos <= len(modelled) \
                and not modelled[pos - 1]:
            prof.cysteines.append(CysteineState(position=pos,
                                                state="unmodelled"))
        elif ss_pairs is None:
            prof.cysteines.append(CysteineState(position=pos,
                                                state="unmodelled"))
        else:
            prof.cysteines.append(CysteineState(position=pos, state="free"))
    return prof


# --- is the candidate set unusually liable? -------------------------------

@dataclass
class Developability:
    """Profiles for one antigen's candidates, with the antigen as background."""

    uniprot: str
    profiles: List[PeptideProfile] = field(default_factory=list)
    background_rate: Dict[str, float] = field(default_factory=dict)
    candidate_rate: Dict[str, float] = field(default_factory=dict)
    n_disulfides: int = 0
    has_structure: bool = False

    def enrichment(self, severity: str) -> float:
        """Motif hits per residue in candidates over the whole antigen.

        One is the neutral value. Above one, the screen is preferentially
        nominating liable sequence - worth knowing, because the propensity
        scales favour hydrophilic, flexible, turn-forming stretches, which is
        also what Asn and Asp deamidation motifs look like.
        """
        bg = self.background_rate.get(severity, float("nan"))
        cand = self.candidate_rate.get(severity, float("nan"))
        if not bg or bg != bg:
            return float("nan")
        return cand / bg

    def summary(self) -> str:
        if not self.profiles:
            return "no candidate screened for developability"
        high = sum(p.n_high for p in self.profiles)
        free = sum(len(p.unpaired_in_peptide) for p in self.profiles)
        flat = sum(1 for p in self.profiles if p.near_isoelectric)
        parts = [f"{len(self.profiles)} candidate(s): {high} high-severity "
                 f"motif hit(s)"]
        enr = self.enrichment("high")
        if enr == enr:
            parts.append(f"{enr:.2f}x the rate over the whole antigen")
        if self.has_structure:
            parts.append(f"{free} cysteine(s) losing a native partner "
                         f"({self.n_disulfides} disulfide(s) in the model)")
        else:
            parts.append("no structure, so cysteine pairing is unknown")
        parts.append(f"{flat} candidate(s) with an isoelectric point within "
                     f"{PI_MARGIN:.1f} of pH {WORKING_PH}")
        return "; ".join(parts)


def _rate(sequence: str) -> Dict[str, float]:
    hits = find_liabilities(sequence)
    n = max(1, len(sequence))
    out = {s: 0.0 for s in SEVERITY_ORDER}
    for h in hits:
        out[h.severity] += 1.0
    return {k: v / n for k, v in out.items()}


def screen(sequence: str, peptides: Sequence[Tuple[str, int, int]], *,
           uniprot: str = "",
           cif_text: Optional[str] = None,
           modelled: Optional[np.ndarray] = None) -> Developability:
    """Profile every candidate and compare it with the whole antigen."""
    ss_pairs: Optional[Set[frozenset]] = None
    if cif_text and uniprot:
        from .structure import disulfides
        try:
            ss_pairs = disulfides(sequence, cif_text, uniprot)
        except Exception:  # noqa: BLE001 - absence is reported, not raised
            ss_pairs = None

    profiles = [profile_peptide(pep, s, e, ss_pairs=ss_pairs,
                                modelled=modelled)
                for pep, s, e in peptides]
    joined = "".join(p.peptide for p in profiles)
    return Developability(
        uniprot=uniprot, profiles=profiles,
        background_rate=_rate(sequence),
        candidate_rate=_rate(joined) if joined else {},
        n_disulfides=len(ss_pairs) if ss_pairs else 0,
        has_structure=ss_pairs is not None,
    )
