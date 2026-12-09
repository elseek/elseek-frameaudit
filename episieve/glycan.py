# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Glycan shielding of candidate epitopes.

A residue can be conserved, exposed and still unreachable, because an N-linked
glycan sits over it. The glycan shield is the principal reason conserved
surfaces of influenza haemagglutinin and coronavirus spike escape antibody:
the carbohydrate is host-derived and poorly immunogenic, so it masks the
protein beneath without presenting a target of its own. Ignoring it is one of
the ways a sequence-only screen nominates epitopes that cannot be raised.

Two kinds of evidence are used.

Sequence. N-linked glycosylation requires the sequon Asn-X-Ser/Thr with X not
proline (Marshall 1972). The sequon is necessary but not sufficient, so sites
are reported as potential rather than occupied, and the Gavel & von Heijne
(1990) observation that Thr-terminated sequons are glycosylated more often than
Ser-terminated ones is carried as a weight rather than a filter.

Structure. Where coordinates are available, a glycan is modelled as a sphere
reaching from the Asn side chain, following the convention used for the
SARS-CoV-2 shield analyses: a complex-type N-glycan extends roughly 15-20 A and
sweeps a large volume, so residues within reach of an occupied sequon are
shielded even when their own solvent accessibility is high. Shielding is graded
by distance rather than applied as a hard mask, because a glycan is flexible
and partial occupancy is normal.

O-linked glycosylation is not predicted. Instead, mucin-like regions of high
serine, threonine and proline content are flagged, which is what matters for
the heavily O-glycosylated attachment proteins RSV G and hMPV G.

References
----------
Marshall, R.D. (1972) Glycoproteins. Annu. Rev. Biochem. 41, 673-702.
Gavel, Y. & von Heijne, G. (1990) Sequence differences between glycosylated and
    non-glycosylated Asn-X-Thr/Ser acceptor sites: implications for protein
    engineering. Protein Eng. 3, 433-442.
Watanabe, Y., Allen, J.D., Wrapp, D., McLellan, J.S. & Crispin, M. (2020)
    Site-specific glycan analysis of the SARS-CoV-2 spike. Science 369, 330-333.
Grant, O.C., Montgomery, D., Ito, K. & Woods, R.J. (2020) Analysis of the
    SARS-CoV-2 spike protein glycan shield reveals implications for immune
    recognition. Sci. Rep. 10, 14991.
Das, S.R. et al. (2010) Glycosylation focuses sequence variation in the
    influenza A virus H1 hemagglutinin globular domain. PLoS Pathog. 6,
    e1001211.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence

import numpy as np

# Asn-X-Ser/Thr, X not Pro. The lookahead keeps overlapping sequons findable.
_SEQUON = re.compile(r"(?=(N[^P][ST]))")

# A complex-type biantennary N-glycan reaches 15-20 A from the Asn and sweeps a
# wide cone. Shielding is full within SHIELD_CORE of the Asn side chain and
# decays linearly to zero at SHIELD_REACH.
SHIELD_CORE = 8.0
SHIELD_REACH = 18.0

# The glycan grows away from the protein surface, so shielding is confined to a
# cone about the outward normal at the Asn rather than applied isotropically.
# An isotropic sphere also masks residues behind the attachment point: modelled
# that way, the N70 glycan of RSV F masks antigenic site 0, yet nirsevimab and
# D25 both bind there with high potency. The outward normal is estimated as the
# vector from the local centre of mass to the Asn side chain.
#
# The half-angle exceeds 90 degrees because a flexible carbohydrate anchored at
# the surface drapes over neighbouring surface residues as well as projecting
# outward; those neighbours lie almost tangentially from the attachment point,
# so a narrow forward cone would miss all of them. It was calibrated against
# nine sites of independently known antibody accessibility (RSV F sites 0, II
# and IV, bound by nirsevimab, palivizumab and 101F; the SARS-CoV-2 NTD
# supersite and receptor-binding motif; the spike HR2 stem helix; influenza HA
# receptor-binding site, Ca2 site and HA2 stem):
#
#     half-angle     75    90   105   120   135   180
#     consistent    7/9   7/9   7/9   8/9   8/9   6/9
#
# 120 degrees is taken as the default, being the more conservative of the two
# best values. The single remaining disagreement is the influenza Ca2 site,
# reported here as unshielded against an expectation of masking; that
# expectation comes from the glycan accumulation seen in modern H1 lineages
# (Das et al. 2010) and does not apply to the 1934 reference strain used here,
# so the model is likely right and the expectation mis-specified.
SHIELD_HALF_ANGLE = 120.0

# Gavel & von Heijne (1990): Asn-X-Thr sequons are occupied more often than
# Asn-X-Ser. Used as a prior weight on occupancy, not as a cut-off.
OCCUPANCY_PRIOR = {"T": 0.9, "S": 0.65}

# Mucin-like O-glycosylated stretches: Ser+Thr+Pro fraction over a window.
MUCIN_WINDOW = 20
MUCIN_MIN_FRACTION = 0.40


@dataclass
class GlycanSite:
    """One potential N-linked glycosylation sequon, in reference numbering."""

    position: int          # the Asn, 1-based
    sequon: str            # the three residues
    occupancy_prior: float
    conserved_fraction: Optional[float] = None   # sequon intact across strains
    # The curated UniProtKB CARBOHYD description, where the entry records that
    # this Asn was observed to carry a glycan. Reported and never scored: the
    # occupancy prior stays the sequence-based one, because the annotation is
    # evidence that the site is used and not a measurement of how often, and
    # because the entry's coverage differs from antigen to antigen, so letting
    # it raise a prior would make a well-studied antigen look more shielded
    # than a poorly studied one for reasons of study effort.
    observed: Optional[str] = None

    def __str__(self) -> str:
        cons = "" if self.conserved_fraction is None else \
            f", intact in {self.conserved_fraction:.0%} of strains"
        seen = ", observed" if self.observed else ""
        return (f"N{self.position} ({self.sequon}, "
                f"prior {self.occupancy_prior:.2f}{cons}{seen})")


@dataclass
class GlycanShield:
    """Sequon inventory and per-residue shielding for one antigen."""

    sites: List[GlycanSite] = field(default_factory=list)
    shielding: np.ndarray = field(default_factory=lambda: np.zeros(0))
    mucin_like: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=bool))
    source: str = "sequence"

    def __len__(self) -> int:
        return len(self.shielding)

    @property
    def n_sites(self) -> int:
        return len(self.sites)

    def unshielded_mask(self, cutoff: float = 0.5) -> np.ndarray:
        """Positions not substantially covered by a modelled glycan."""
        if not len(self.shielding):
            return np.ones(0, dtype=bool)
        return self.shielding < cutoff

    def region_shielding(self, start: int, end: int) -> float:
        """Mean shielding over a 1-based inclusive interval."""
        if not len(self.shielding):
            return 0.0
        lo, hi = max(0, start - 1), min(len(self.shielding), end)
        return float(self.shielding[lo:hi].mean()) if hi > lo else 0.0

    def summary(self) -> str:
        if not self.sites:
            return f"no N-glycosylation sequon found ({self.source})"
        covered = float((self.shielding >= 0.5).mean()) if len(self.shielding) else 0.0
        mucin = int(self.mucin_like.sum()) if len(self.mucin_like) else 0
        parts = [f"{self.n_sites} N-sequon(s) ({self.source})"]
        seen = sum(1 for s in self.sites if s.observed)
        if seen:
            parts.append(f"{seen} annotated N-linked in UniProtKB")
        if self.source != "sequence":
            parts.append(f"{100.0 * covered:.0f}% of residues shielded")
        if mucin:
            parts.append(f"{mucin} residue(s) in mucin-like O-glycosylated stretches")
        return "; ".join(parts)


def find_sequons(sequence: str,
                 observed: Optional[Mapping[int, str]] = None) -> List[GlycanSite]:
    """All Asn-X-Ser/Thr sequons in a sequence, 1-based on the Asn."""
    sites: List[GlycanSite] = []
    for m in _SEQUON.finditer(sequence):
        triple = m.group(1)
        pos = m.start() + 1
        sites.append(GlycanSite(
            position=pos,
            sequon=triple,
            occupancy_prior=OCCUPANCY_PRIOR.get(triple[2], 0.65),
            observed=(observed or {}).get(pos),
        ))
    return sites


def curated_sites(accession: str, sequence: str, *,
                  cache_dir: Optional[Path] = None,
                  allow_network: bool = True) -> Dict[int, str]:
    """Reference positions whose Asn UniProtKB records as N-glycosylated.

    A sequon is necessary but not sufficient for occupancy, so an entry that
    names the site is better evidence than the triplet alone. The feature
    coordinates belong to the entry's own sequence, which for twelve of the
    catalogued antigens is a different isolate, so they are carried onto the
    reference through the same global alignment the topology tier uses rather
    than taken as reference positions. O-linked features are excluded: the
    mucin-like track is a separate, sequence-based estimate and conflating the
    two would double-count.
    """
    from .acquire import uniprot as up
    from .align import coordinate_map

    entry = up.entry_record(accession, cache_dir=cache_dir,
                            allow_network=allow_network)
    cmap = coordinate_map(sequence, entry["sequence"])
    out: Dict[int, str] = {}
    for feat in entry["features"]:
        if feat["kind"] != "glycosylation":
            continue
        desc = feat["description"]
        if "n-linked" not in desc.lower():
            continue
        mapped = cmap.map_interval(feat["start"], feat["end"])
        if mapped is None:
            continue            # the site falls in a segment the reference lacks
        pos = mapped[0]
        # Only where the reference actually has an Asn there: a mapped
        # position whose residue differs is a site this strain has lost.
        if 1 <= pos <= len(sequence) and sequence[pos - 1] == "N":
            out[pos] = desc
    return out


def sequon_conservation(sites: Sequence[GlycanSite],
                        columns: Sequence[str]) -> None:
    """Annotate each site with how often the sequon survives across strains.

    ``columns`` must be in the reference frame: ``columns[i]`` holds the residue
    of every aligned sequence at reference position ``i + 1``, which is what
    :meth:`episieve.align.Alignment.columns_on_reference` returns. Passing raw
    alignment rows instead would be wrong, because a gapped multiple alignment
    is longer than the reference and its column *i* is not reference position
    ``i + 1``.

    A sequon present in the reference but absent from most circulating strains
    is not a shield worth avoiding; one that is universally present is a hard
    constraint on where an epitope can be placed.
    """
    if not columns:
        return
    n = len(columns)
    for site in sites:
        i = site.position - 1
        if i + 2 >= n:
            site.conserved_fraction = None
            continue
        c0, c1, c2 = columns[i], columns[i + 1], columns[i + 2]
        depth = min(len(c0), len(c1), len(c2))
        intact = total = 0
        for k in range(depth):
            a, b, c = c0[k], c1[k], c2[k]
            if "-" in (a, b, c):
                continue
            total += 1
            if a == "N" and b != "P" and c in "ST":
                intact += 1
        site.conserved_fraction = (intact / total) if total else None


def _mucin_like(sequence: str) -> np.ndarray:
    """Flag windows whose Ser+Thr+Pro fraction marks likely O-glycosylation."""
    n = len(sequence)
    flag = np.zeros(n, dtype=bool)
    if n < MUCIN_WINDOW:
        return flag
    is_stp = np.array([1.0 if c in "STP" else 0.0 for c in sequence])
    kernel = np.ones(MUCIN_WINDOW) / MUCIN_WINDOW
    frac = np.convolve(is_stp, kernel, mode="valid")
    for i, f in enumerate(frac):
        if f >= MUCIN_MIN_FRACTION:
            flag[i:i + MUCIN_WINDOW] = True
    return flag


def from_sequence(sequence: str,
                  columns: Optional[Sequence[str]] = None,
                  observed: Optional[Mapping[int, str]] = None) -> GlycanShield:
    """Sequon inventory with the sequon triplet marked and nothing else.

    Only the Asn-X-Ser/Thr residues themselves are given a shielding value,
    scaled by occupancy prior and, where strain data were supplied, by how
    often the sequon is intact. No neighbour is marked: without coordinates
    there is no defensible way to say which residues a glycan covers, and a
    linear window would mask residues that are far away in space while missing
    those a fold brings close. A candidate epitope containing a sequon is still
    flagged, which is the part that does not need geometry.
    """
    sites = find_sequons(sequence, observed)
    if columns:
        sequon_conservation(sites, columns)
    shield = np.zeros(len(sequence))
    for site in sites:
        prior = site.occupancy_prior
        if site.conserved_fraction is not None:
            prior *= site.conserved_fraction
        for off in range(3):
            j = site.position - 1 + off
            if 0 <= j < len(shield):
                shield[j] = max(shield[j], prior)
    return GlycanShield(sites=sites, shielding=shield,
                        mucin_like=_mucin_like(sequence), source="sequence")


def sequon_distance(sequence: str, cif_text: str, uniprot: str, *,
                    homology=None) -> np.ndarray:
    """Distance in angstrom from each residue to the nearest sequon Asn.

    The raw geometry behind the shielding model, with no cone, no occupancy
    prior and no cut-off, so that the relation between glycan proximity and
    anything measured independently can be examined without the model's own
    parameters standing in the way. Positions not modelled, and positions in a
    structure with no modelled sequon, are returned as NaN.
    """
    from .structure import residue_geometry

    positions, asn_side, _ = residue_geometry(sequence, cif_text, uniprot,
                                              homology=homology)
    sites = [s.position for s in find_sequons(sequence) if s.position in asn_side]
    out = np.full(len(sequence), np.nan)
    if not sites:
        return out
    # Every modelled copy of every sequon, kept separate. Averaging the copies
    # of a symmetric oligomer would place each point on the symmetry axis and
    # make every distance meaninglessly short.
    anchors = np.array([c for p in sites for c in asn_side[p]], dtype=float)
    for pos, copies in positions.items():
        best = min(float(np.linalg.norm(anchors - c, axis=1).min()) for c in copies)
        out[pos - 1] = best
    return out


def from_structure(sequence: str, cif_text: str, uniprot: str,
                   columns: Optional[Sequence[str]] = None,
                   *, core: float = SHIELD_CORE,
                   reach: float = SHIELD_REACH,
                   homology=None,
                   observed: Optional[Mapping[int, str]] = None) -> GlycanShield:
    """Sequon inventory plus distance-graded shielding from coordinates.

    For every sequon whose Asn is modelled, residues are shielded in proportion
    to how close they lie to that Asn's side chain: fully within ``core``,
    falling linearly to zero at ``reach``. The glycan itself is not built; its
    span is represented as a sphere, which is the convention used in the
    published spike-shield analyses and avoids claiming a precise conformation
    for a flexible carbohydrate.

    The shielding assigned to a residue is the strongest from any single
    sequon, scaled by that sequon's occupancy prior and, where strain data were
    supplied, by how often the sequon is intact. Contributions are not summed,
    because two glycans over one residue do not make it more than covered.
    """
    from .structure import outward_normal, residue_geometry

    positions, asn_side, all_atoms = residue_geometry(
        sequence, cif_text, uniprot, homology=homology)

    # Sequons are found on the antigen's own sequence, while the asparagine
    # coordinates come from whatever was solved. Under a homology transfer a
    # sequon the antigen has and the relative does not simply has no modelled
    # asparagine, and is reported as a sequon without a projected shield rather
    # than given the coordinates of whichever residue the relative has there.
    sites = find_sequons(sequence, observed)
    if columns:
        sequon_conservation(sites, columns)

    cloud = np.asarray(all_atoms, dtype=float) if all_atoms else None
    shield = np.zeros(len(sequence))
    modelled_sites = 0
    for site in sites:
        anchors = asn_side.get(site.position)
        if not anchors:
            # Sequon present in the sequence but its Asn is not modelled: fall
            # back to flagging the sequon itself rather than inventing a span.
            for off in range(3):
                j = site.position - 1 + off
                if 0 <= j < len(shield):
                    shield[j] = max(shield[j], site.occupancy_prior)
            continue
        modelled_sites += 1
        weight = site.occupancy_prior
        if site.conserved_fraction is not None:
            weight *= site.conserved_fraction
        if weight <= 0.0:
            continue
        cos_limit = math.cos(math.radians(SHIELD_HALF_ANGLE))
        for anchor in anchors:
            axis = outward_normal(anchor, cloud)
            for unp, centres in positions.items():
                best = 0.0
                for c in centres:
                    v = c - anchor
                    d = float(np.linalg.norm(v))
                    if d >= reach:
                        continue
                    if d <= 1e-6:
                        best = 1.0
                        break
                    if axis is not None and float(v @ axis) / d < cos_limit:
                        continue  # beside or behind the attachment point
                    frac = 1.0 if d <= core else (reach - d) / (reach - core)
                    best = max(best, frac)
                if best > 0.0:
                    shield[unp - 1] = max(shield[unp - 1], weight * best)

    source = f"structure ({modelled_sites}/{len(sites)} sequons modelled)"
    return GlycanShield(sites=sites, shielding=shield,
                        mucin_like=_mucin_like(sequence), source=source)
