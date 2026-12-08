# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Composite scoring and ranking of epitopes and antigens.

Components are mapped onto [0, 1] and combined by a weighted geometric mean,
so that a low value on any one criterion cannot be offset by a high value on
another:

``conservation``   mean per-residue conservation over the region (already 0-1).
``antigenicity``   logistic of the combined B-cell propensity z-score; a region
                   at the protein's median scores 0.5.
``accessibility``  measured where a structure is available, inferred otherwise.
                   With coordinates it is the geometric mean of a relative
                   solvent accessibility term and a protrusion (CX) term, both
                   standardised within the structure. Without coordinates it
                   falls back to the logistic of the standardised log Emini
                   probability; the published Emini cut-off of 1.0 is a
                   decision rule rather than a scale, since the statistic is a
                   product over the window divided by 0.37**n, so dividing by
                   1.0 pins every candidate at 1.0. Which source was used is
                   recorded per epitope.
``tcell``          fraction of the reference allele panel with a predicted
                   binder covering the region. Omitted, and its weight
                   redistributed, when IEDB was unreachable.

Regions in a zone absent from the mature virion surface (signal peptide,
transmembrane anchor, cytoplasmic tail) are excluded rather than down-weighted.
Two multiplicative penalties then apply: Kyte-Doolittle hydropathy, and loss of
conservation in recent strains relative to older ones.

N-glycan shielding is computed and reported for every candidate but is not
multiplied into the composite unless asked for. Against antibody footprints
from solved complexes it carries no measurable information about which exposed
residues antibodies reach, so it is presented as a flag on the result rather
than allowed to reorder it. The reasoning and the figures are with
``APPLY_GLYCAN_PENALTY`` below.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Dict, List, Optional, Sequence

import numpy as np

from .bcell import BCellProfiles, EpitopeRegion
from .catalog import Antigen, Virus
from .conservation import ConservationTrack
from .tcell import TCellResult, region_summary
from .topology import Topology

if TYPE_CHECKING:  # import cycle: both import score's dataclasses indirectly
    from .glycan import GlycanShield
    from .structure import StructureTrack

DEFAULT_WEIGHTS: Dict[str, float] = {
    "conservation": 0.30,
    "antigenicity": 0.30,
    "accessibility": 0.20,
    "tcell": 0.20,
}

_EPS = 1e-3

# Loss of conservation in recent strains relative to older ones is the
# signature of ongoing escape. The penalty is deliberately gentler than the
# glycan one: a drift estimate rests on how the two cohorts were sampled, not
# on a physical measurement.
DRIFT_PENALTY_FLOOR = 0.5
DRIFT_PENALTY_SLOPE = 1.5

# A fully shielded region keeps a floor rather than scoring zero: glycan
# occupancy is partial and the carbohydrate is flexible, so shielding lowers
# the odds of a usable epitope without ruling one out.
GLYCAN_PENALTY_FLOOR = 0.25
GLYCAN_PENALTY_SLOPE = 0.75

# The glycan penalty is computed and reported for every epitope but, by
# default, is not multiplied into the composite. Measured against 1435
# antibody footprints from 919 solved complexes of SARS-CoV-2 spike and 329
# from influenza HA, glycan proximity carries no information about which
# exposed residues antibodies touch once position along the chain is
# controlled: the position-stratified ROC-AUC of raw distance to the nearest
# modelled sequon is 0.490 on spike and 0.501 on HA, and including the penalty
# lowers agreement with contact on both (0.599 to 0.575, and 0.505 to 0.491).
# That is not a refutation of the glycan shield, which is well established; it
# says the available label sets cannot resolve it, partly because a solved
# complex exists only where an antibody did reach its site. A term with no
# measured support should not silently reorder candidates, so it is reported
# instead, and ``apply_glycan_penalty=True`` restores it for anyone who wants
# virion-context reachability priced in. See :mod:`episieve.benchmark`.
APPLY_GLYCAN_PENALTY = False


@dataclass
class ScoredEpitope:
    virus: str
    virus_name: str
    gene: str
    antigen_name: str
    role: str
    reference: str
    start: int
    end: int
    peptide: str
    composite: float
    components: Dict[str, float]
    zone: str
    conservation: float
    identity: float
    combined_z: float
    n_methods_supporting: int
    hydropathy: float
    hydropathy_penalty: float
    glycan_shielding: float = 0.0
    glycan_penalty: float = 1.0
    drift: float = 0.0
    drift_penalty: float = 1.0
    n_sequons: int = 0
    # Of those sequons, how many the antigen's UniProtKB entry annotates as
    # carrying a glycan. Reported and never scored: a site is annotated
    # because somebody looked at it, so treating annotation as evidence of
    # occupancy would weight the best-studied antigens against themselves.
    n_sequons_annotated: int = 0
    rsa: Optional[float] = None
    protrusion: Optional[float] = None
    accessibility_source: str = "propensity:emini"
    source: str = "propensity"
    method_scores: Dict[str, float] = field(default_factory=dict)
    tcell: Dict[str, float] = field(default_factory=dict)

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class ScoredAntigen:
    virus: str
    virus_name: str
    gene: str
    antigen_name: str
    role: str
    reference: str
    length: int
    n_homologues: int
    mean_conservation: float
    accessible_fraction: float
    n_epitopes: int
    best_composite: float
    mean_top3_composite: float
    antigen_score: float
    topology: str
    alignment_method: str
    tcell_available: bool
    structure: str = "no structure used (sequence propensity only)"
    # Which kind of evidence the exposure came from: direct, homologue,
    # predicted, or none. The sentence above says so too, but a reader
    # filtering a table needs one word, not prose to parse.
    structure_tier: str = "none"
    glycan: str = ""
    notes: str = ""


def _logistic(z: float, scale: float = 1.0) -> float:
    """Numerically stable logistic: math.exp overflows for large |z|."""
    x = z / scale
    if x >= 0.0:
        return 1.0 / (1.0 + math.exp(-x))
    e = math.exp(x)
    return e / (1.0 + e)


def _weighted_geometric_mean(values: Dict[str, float], weights: Dict[str, float]) -> float:
    total = sum(weights[k] for k in values)
    if total <= 0:
        return 0.0
    acc = 0.0
    for key, val in values.items():
        acc += weights[key] * math.log(max(val, _EPS))
    return math.exp(acc / total)


def _drift_penalty(drift: float) -> float:
    """Multiplicative penalty for conservation lost in recent strains."""
    if drift <= 0.0:
        return 1.0
    return max(DRIFT_PENALTY_FLOOR, 1.0 - DRIFT_PENALTY_SLOPE * float(drift))


def _glycan_penalty(shielding: float) -> float:
    """Multiplicative penalty for N-glycan coverage of a region."""
    frac = float(np.clip(shielding, 0.0, 1.0))
    return max(GLYCAN_PENALTY_FLOOR, 1.0 - GLYCAN_PENALTY_SLOPE * frac)


def _robust_z(values: np.ndarray) -> np.ndarray:
    """Median/MAD standardisation that tolerates NaN and a degenerate spread."""
    finite = values[np.isfinite(values)]
    if not len(finite):
        return np.zeros_like(values)
    median = float(np.median(finite))
    mad = float(np.median(np.abs(finite - median)))
    scale = 1.4826 * mad
    if scale < 1e-9:
        scale = float(np.std(finite)) or 1.0
    return np.clip((values - median) / scale, -12.0, 12.0)


def _hydropathy_penalty(kd: float) -> float:
    """Multiplicative penalty for hydrophobic regions.

    Solvent-exposed loops average well below zero on the Kyte-Doolittle scale.
    The penalty is 1.0 for anything at or below neutral and falls linearly to
    0.25 at +2.5, the hydropathy of a membrane-associated stretch.
    """
    if kd <= 0.0:
        return 1.0
    return max(0.25, 1.0 - 0.3 * kd)


def score_epitopes(
    virus: Virus,
    antigen: Antigen,
    regions: Sequence[EpitopeRegion],
    profiles: BCellProfiles,
    conservation: ConservationTrack,
    topology: Topology,
    tcell: Optional[TCellResult] = None,
    *,
    weights: Optional[Dict[str, float]] = None,
    require_accessible: bool = True,
    min_accessible_fraction: float = 0.6,
    structure: Optional["StructureTrack"] = None,
    shield: Optional["GlycanShield"] = None,
    drift: Optional[np.ndarray] = None,
    apply_glycan_penalty: bool = APPLY_GLYCAN_PENALTY,
    min_conservation: Optional[float] = None,
) -> List[ScoredEpitope]:
    """Score and filter candidate regions for one antigen.

    ``structure`` and ``shield`` are optional. When a structure is supplied the
    accessibility component is measured from coordinates instead of inferred
    from propensity; when a shield is supplied a glycan penalty is applied. The
    source of every accessibility value is recorded on the epitope so a run can
    be audited.

    ``min_conservation`` imposes a hard floor on a region's mean conservation,
    in place of the soft weighting the composite applies. The two are not
    interchangeable: conservation carries the largest single weight, yet a
    weighted geometric mean lets an exposed, strongly antigenic loop keep a
    competitive score while being one of the most variable stretches of the
    protein, and the escape-annotation benchmark in docs/BENCHMARK.md shows
    that is what happens in practice -- the default shortlist is no less dense
    in escape-mapped positions than the surface it is drawn from. A floor is
    the constraint that actually excludes those regions, and it is reported
    separately because it changes which epitopes exist rather than their order.
    """
    wt = {**DEFAULT_WEIGHTS, **(weights or {})}
    accessible = topology.accessible_mask()
    tcell_track = tcell.combined_promiscuity() if tcell is not None else None

    rsa_z = prot_z = None
    if structure is not None and structure.modelled.any():
        rsa_z = _robust_z(structure.rsa)
        prot_z = _robust_z(structure.protrusion)

    scored: List[ScoredEpitope] = []
    for reg in regions:
        sl = slice(reg.start - 1, reg.end)

        frac_accessible = float(accessible[sl].mean()) if len(accessible) >= reg.end else 1.0
        if require_accessible and frac_accessible < min_accessible_fraction:
            continue

        cons = reg.conservation if reg.conservation is not None else float(
            conservation.conservation[sl].mean()
        )
        if min_conservation is not None and cons < min_conservation:
            continue
        ident = reg.identity if reg.identity is not None else float(
            conservation.identity[sl].mean()
        )

        rsa_mean = prot_mean = None
        acc_source = "propensity:emini"
        if rsa_z is not None and structure is not None and \
                structure.modelled[sl].mean() >= 0.5:
            rsa_mean = float(np.nanmean(structure.rsa[sl]))
            prot_mean = float(np.nanmean(structure.protrusion[sl]))
            acc_terms = {
                "rsa": _logistic(float(np.nanmean(rsa_z[sl]))),
                "protrusion": _logistic(float(np.nanmean(prot_z[sl]))),
            }
            accessibility = _weighted_geometric_mean(
                acc_terms, {"rsa": 0.65, "protrusion": 0.35})
            acc_source = f"structure:{structure.record.pdb_id}"
        else:
            accessibility = _logistic(float(profiles.z_profiles["emini"][sl].mean()))

        components: Dict[str, float] = {
            "conservation": float(np.clip(cons, 0.0, 1.0)),
            "antigenicity": _logistic(reg.combined),
            "accessibility": accessibility,
        }
        if tcell_track is not None:
            components["tcell"] = float(np.clip(tcell_track[sl].mean(), 0.0, 1.0))

        penalty = _hydropathy_penalty(reg.hydropathy or 0.0)
        shielding = shield.region_shielding(reg.start, reg.end) if shield else 0.0
        gpen = _glycan_penalty(shielding)
        n_sequons = n_annotated = 0
        if shield is not None:
            within = [st_ for st_ in shield.sites
                      if reg.start <= st_.position <= reg.end]
            n_sequons = len(within)
            n_annotated = sum(1 for st_ in within if st_.observed)
        drift_mean = 0.0
        if drift is not None and len(drift) >= reg.end:
            drift_mean = float(np.nanmean(drift[sl]))
        dpen = _drift_penalty(drift_mean)
        composite = _weighted_geometric_mean(components, wt) * penalty * dpen
        if apply_glycan_penalty:
            composite *= gpen

        scored.append(
            ScoredEpitope(
                virus=virus.key, virus_name=virus.name, gene=antigen.gene,
                antigen_name=antigen.name, role=antigen.role,
                reference=antigen.reference,
                start=reg.start, end=reg.end, peptide=reg.peptide,
                composite=composite, components=components,
                zone=topology.zone_of(reg.start, reg.end),
                conservation=cons, identity=ident, combined_z=reg.combined,
                n_methods_supporting=reg.n_methods_supporting,
                hydropathy=reg.hydropathy or 0.0, hydropathy_penalty=penalty,
                glycan_shielding=shielding, glycan_penalty=gpen,
                drift=drift_mean, drift_penalty=dpen,
                n_sequons=n_sequons, n_sequons_annotated=n_annotated,
                rsa=rsa_mean, protrusion=prot_mean,
                accessibility_source=acc_source,
                source=reg.source, method_scores=dict(reg.scores),
                tcell=region_summary(tcell, reg.start, reg.end) if tcell else {},
            )
        )

    scored.sort(key=lambda e: -e.composite)
    return scored


def score_antigen(
    virus: Virus,
    antigen: Antigen,
    epitopes: Sequence[ScoredEpitope],
    conservation: ConservationTrack,
    topology: Topology,
    *,
    n_homologues: int,
    alignment_method: str,
    tcell_available: bool,
    structure: Optional["StructureTrack"] = None,
    shield: Optional["GlycanShield"] = None,
    notes: str = "",
) -> ScoredAntigen:
    """Summarise an antigen from its scored epitopes.

    The antigen score is the mean composite of the three best epitopes, times
    the mean conservation of the antigen. Taking three rather than one favours
    antigens offering several independent candidates, as needed for a
    multi-epitope construct or a peptide panel.
    """
    comps = sorted((e.composite for e in epitopes), reverse=True)
    best = comps[0] if comps else 0.0
    top3 = float(np.mean(comps[:3])) if comps else 0.0
    accessible = topology.accessible_mask()
    mean_cons = float(conservation.conservation.mean())

    return ScoredAntigen(
        virus=virus.key, virus_name=virus.name, gene=antigen.gene,
        antigen_name=antigen.name, role=antigen.role, reference=antigen.reference,
        length=len(conservation.reference_seq), n_homologues=n_homologues,
        mean_conservation=mean_cons,
        accessible_fraction=float(accessible.mean()) if len(accessible) else 1.0,
        n_epitopes=len(epitopes), best_composite=best, mean_top3_composite=top3,
        antigen_score=top3 * mean_cons,
        topology=topology.summary(), alignment_method=alignment_method,
        tcell_available=tcell_available,
        structure=_structure_summary(structure),
        structure_tier=(structure.record.tier if structure is not None
                        else "none"),
        glycan=shield.summary() if shield is not None else "",
        notes=notes,
    )


def _structure_summary(track: Optional["StructureTrack"]) -> str:
    if track is None:
        return "no structure used (sequence propensity only)"
    from .structure import summary as structure_summary
    return structure_summary(track)


def rank_antigens(antigens: Sequence[ScoredAntigen]) -> List[ScoredAntigen]:
    return sorted(antigens, key=lambda a: -a.antigen_score)


def rank_epitopes(epitopes: Sequence[ScoredEpitope], limit: Optional[int] = None
                  ) -> List[ScoredEpitope]:
    out = sorted(epitopes, key=lambda e: -e.composite)
    return out[:limit] if limit else out
