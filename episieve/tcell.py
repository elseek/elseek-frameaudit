# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""T-cell epitope prediction through the IEDB Analysis Resource.

MHC binding is a learned function of peptide sequence and is not reimplemented
here. Predictions are delegated to the IEDB tools API, which fronts NetMHCpan,
SMM, ANN and the consensus methods. When the service cannot be reached the
pipeline records that T-cell evidence is unavailable and proceeds on the
B-cell and conservation evidence; no values are imputed.

Results are reduced to a per-residue promiscuity track: the number of
reference alleles with a predicted binder covering that residue, as a proxy
for immunogenicity across a population.

Default allele panels are the IEDB reference sets, selected for population
coverage.

References
----------
Reynisson, B. et al. (2020) NetMHCpan-4.1 and NetMHCIIpan-4.0. Nucleic Acids
    Res. 48, W449-W454.
Weiskopf, D. et al. (2013) Comprehensive analysis of dengue virus-specific
    responses supports an HLA-linked protective role for CD8+ T cells.
    PNAS 110, E2046-E2053.  [MHC class I reference panel]
Greenbaum, J. et al. (2011) Functional classification of class II human
    leukocyte antigen (HLA) molecules reveals seven different supertypes.
    Immunogenetics 63, 325-335.  [MHC class II reference panel]
Vita, R. et al. (2019) The Immune Epitope Database (IEDB): 2018 update.
    Nucleic Acids Res. 47, D339-D343.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from . import http

MHCI_URL = "https://tools-cluster-interface.iedb.org/tools_api/mhci/"
MHCII_URL = "https://tools-cluster-interface.iedb.org/tools_api/mhcii/"

# IEDB class I reference panel (Weiskopf et al., 2013): broad global coverage.
MHCI_REFERENCE_PANEL = [
    "HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*11:01", "HLA-A*23:01",
    "HLA-A*24:02", "HLA-A*26:01", "HLA-A*30:01", "HLA-A*30:02", "HLA-A*31:01",
    "HLA-A*32:01", "HLA-A*33:01", "HLA-A*68:01", "HLA-A*68:02",
    "HLA-B*07:02", "HLA-B*08:01", "HLA-B*15:01", "HLA-B*35:01", "HLA-B*40:01",
    "HLA-B*44:02", "HLA-B*44:03", "HLA-B*51:01", "HLA-B*53:01", "HLA-B*57:01",
    "HLA-B*58:01",
]

# A compact 12-allele subset of the panel above, used by default to keep a
# whole-proteome scan tractable; it still spans the major A and B supertypes.
MHCI_DEFAULT_PANEL = [
    "HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*24:02", "HLA-A*11:01",
    "HLA-A*26:01", "HLA-B*07:02", "HLA-B*08:01", "HLA-B*15:01", "HLA-B*40:01",
    "HLA-B*44:02", "HLA-B*58:01",
]

# IEDB class II reference panel (Greenbaum et al., 2011).
MHCII_DEFAULT_PANEL = [
    "HLA-DRB1*03:01", "HLA-DRB1*07:01", "HLA-DRB1*15:01", "HLA-DRB3*01:01",
    "HLA-DRB3*02:02", "HLA-DRB4*01:01", "HLA-DRB5*01:01",
]

# Conventional significance cut-offs on the predicted percentile rank.
MHCI_RANK_CUTOFF = 1.0
MHCII_RANK_CUTOFF = 5.0


@dataclass
class Binding:
    """One predicted peptide-MHC binding event, 1-based inclusive."""

    allele: str
    start: int
    end: int
    peptide: str
    percentile_rank: float
    score: Optional[float] = None
    ic50: Optional[float] = None
    mhc_class: str = "I"


@dataclass
class TCellResult:
    """MHC predictions for one antigen, plus the derived per-residue tracks."""

    sequence_length: int
    bindings: List[Binding] = field(default_factory=list)
    promiscuity_i: Optional[np.ndarray] = None
    promiscuity_ii: Optional[np.ndarray] = None
    alleles_i: List[str] = field(default_factory=list)
    alleles_ii: List[str] = field(default_factory=list)
    method: str = ""
    available: bool = False
    note: str = ""

    def combined_promiscuity(self) -> Optional[np.ndarray]:
        """Mean of the class I and class II tracks, each scaled by its own
        panel size so the classes contribute equally."""
        parts = []
        if self.promiscuity_i is not None and self.alleles_i:
            parts.append(self.promiscuity_i / len(self.alleles_i))
        if self.promiscuity_ii is not None and self.alleles_ii:
            parts.append(self.promiscuity_ii / len(self.alleles_ii))
        if not parts:
            return None
        return np.mean(parts, axis=0)


# Class I and class II label the percentile column differently
# ("percentile_rank" vs "rank"), and the consensus methods add further
# variants, so each known spelling is tried in turn.
_RANK_COLUMNS = ("percentile_rank", "rank", "consensus_percentile_rank",
                 "smm_percentile_rank", "ann_percentile_rank")


class IedbFormatError(RuntimeError):
    """Raised when an IEDB response carries no recognisable rank column."""


def _parse_tsv(text: str, allele_fallback: str, mhc_class: str,
               rank_cutoff: float) -> List[Binding]:
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        return []
    header = lines[0].split("\t")
    idx = {name: i for i, name in enumerate(header)}
    required = {"start", "end", "peptide"}
    if not required.issubset(idx):
        raise IedbFormatError(
            f"unexpected IEDB columns {header[:8]}; missing {sorted(required - set(idx))}"
        )

    rank_col = next((c for c in _RANK_COLUMNS if c in idx), None)
    if rank_col is None:
        # Returning no bindings here would be indistinguishable from an
        # antigen with no predicted binders, so fail instead.
        raise IedbFormatError(
            f"no rank column in IEDB response; columns were {header}"
        )

    out: List[Binding] = []
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) != len(header):
            continue

        def num(key: str) -> Optional[float]:
            if key not in idx:
                return None
            try:
                return float(parts[idx[key]])
            except (ValueError, IndexError):
                return None

        rank = num(rank_col)
        if rank is None or rank > rank_cutoff:
            continue
        out.append(
            Binding(
                allele=parts[idx["allele"]] if "allele" in idx else allele_fallback,
                start=int(parts[idx["start"]]),
                end=int(parts[idx["end"]]),
                peptide=parts[idx["peptide"]],
                percentile_rank=rank,
                score=num("score"),
                ic50=num("ic50"),
                mhc_class=mhc_class,
            )
        )
    return out


def _promiscuity(bindings: Sequence[Binding], length: int, mhc_class: str) -> np.ndarray:
    """Per-residue count of distinct alleles with a predicted binder covering
    the residue."""
    per_residue: List[set] = [set() for _ in range(length)]
    for b in bindings:
        if b.mhc_class != mhc_class:
            continue
        for i in range(max(0, b.start - 1), min(length, b.end)):
            per_residue[i].add(b.allele)
    return np.array([len(s) for s in per_residue], dtype=float)


def _request(url: str, method: str, sequence: str, allele: str, lengths: Sequence[int]) -> str:
    resp = http.post(
        url,
        data={
            "method": method,
            "sequence_text": sequence,
            "allele": allele,
            "length": ",".join(str(x) for x in lengths),
        },
        timeout=300,
        retries=2,
    )
    return resp.text


def predict(
    sequence: str,
    *,
    alleles_i: Optional[Sequence[str]] = None,
    alleles_ii: Optional[Sequence[str]] = None,
    method_i: str = "netmhcpan_el",
    method_ii: str = "netmhciipan_el",
    lengths_i: Sequence[int] = (9,),
    lengths_ii: Sequence[int] = (15,),
    rank_cutoff_i: float = MHCI_RANK_CUTOFF,
    rank_cutoff_ii: float = MHCII_RANK_CUTOFF,
    pause: float = 0.5,
    skip_class_ii: bool = False,
) -> TCellResult:
    """Predict MHC class I (and optionally class II) binders for one antigen.

    Alleles are submitted separately so that requests stay small and one
    failing allele does not lose the run.
    """
    alleles_i = list(alleles_i if alleles_i is not None else MHCI_DEFAULT_PANEL)
    alleles_ii = [] if skip_class_ii else list(
        alleles_ii if alleles_ii is not None else MHCII_DEFAULT_PANEL
    )

    result = TCellResult(sequence_length=len(sequence))
    bindings: List[Binding] = []
    ok_i: List[str] = []
    ok_ii: List[str] = []
    failures: List[str] = []

    for allele in alleles_i:
        try:
            text = _request(MHCI_URL, method_i, sequence, allele, lengths_i)
            bindings.extend(_parse_tsv(text, allele, "I", rank_cutoff_i))
            ok_i.append(allele)
        except Exception as exc:
            failures.append(f"{allele}: {type(exc).__name__}")
        time.sleep(pause)

    for allele in alleles_ii:
        try:
            text = _request(MHCII_URL, method_ii, sequence, allele, lengths_ii)
            bindings.extend(_parse_tsv(text, allele, "II", rank_cutoff_ii))
            ok_ii.append(allele)
        except Exception as exc:
            failures.append(f"{allele}: {type(exc).__name__}")
        time.sleep(pause)

    result.bindings = bindings
    result.alleles_i = ok_i
    result.alleles_ii = ok_ii
    result.available = bool(ok_i or ok_ii)
    result.method = f"IEDB {method_i}" + (f" + {method_ii}" if ok_ii else "")

    if ok_i:
        result.promiscuity_i = _promiscuity(bindings, len(sequence), "I")
    if ok_ii:
        result.promiscuity_ii = _promiscuity(bindings, len(sequence), "II")

    if not result.available:
        result.note = "IEDB unreachable; T-cell evidence omitted"
        if failures:
            result.note += f" ({failures[0]})"
    elif failures:
        result.note = f"{len(failures)} allele(s) failed: " + ", ".join(failures[:3])

    return result


def region_summary(result: TCellResult, start: int, end: int) -> Dict[str, float]:
    """Summarise T-cell evidence over a 1-based inclusive span."""
    out: Dict[str, float] = {}
    if not result.available:
        return out
    inside = [b for b in result.bindings if not (b.end < start or b.start > end)]
    cls_i = {b.allele for b in inside if b.mhc_class == "I"}
    cls_ii = {b.allele for b in inside if b.mhc_class == "II"}
    out["mhc_i_alleles"] = float(len(cls_i))
    out["mhc_ii_alleles"] = float(len(cls_ii))
    out["mhc_i_binders"] = float(sum(1 for b in inside if b.mhc_class == "I"))
    out["mhc_ii_binders"] = float(sum(1 for b in inside if b.mhc_class == "II"))
    if result.alleles_i:
        out["mhc_i_coverage"] = len(cls_i) / len(result.alleles_i)
    if result.alleles_ii:
        out["mhc_ii_coverage"] = len(cls_ii) / len(result.alleles_ii)
    return out
