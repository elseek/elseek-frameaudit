# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Conformational epitope patches: contiguous surface, discontinuous sequence.

The propensity scales model a sliding window of sequence, so a site assembled
from parts of the chain that are far apart cannot be called by them however
strong it is. The palivizumab epitope of the RSV fusion glycoprotein, antigenic
site II, is the standard demonstration: a helix-turn-helix at residues 254-277
that a linear screen does not nominate. Most neutralising epitopes on class I
fusion glycoproteins are of this kind.

This module works in the other direction. Rather than scoring sequence windows
and hoping they coincide with surface, it takes the surface of a solved
structure and grows patches on it, then reports each patch as the set of
sequence segments it happens to span.

Calibration against measured footprints
---------------------------------------
Nothing here is sized by intuition. The 772 antibody footprints curated from
solved complexes of SARS-CoV-2 spike (see :mod:`episieve.benchmark`) give the
geometry directly: a median of 17 contact residues, a radius of gyration of
10.7 A, a median 17.7 A from the footprint centroid to its furthest residue and
a median maximum extent of 31 A across. Published interface areas of 700-900 A2
say the same thing in other units.

So the search radius is 18 A, the measured distance from centre to edge. Patch
size is fixed at the measured median of 17 residues rather than left to the
geometry, because a paratope buries a roughly constant area while a geometric
cap does not: on a sharp protrusion a cap of fixed radius collects six residues
and in a shallow groove forty. The geometry decides *which* residues, the
measurement decides *how many*.

A plain distance ball is wrong on a convex surface for the same reason it was
wrong for glycan shielding: most of what lies within 18 A of a surface residue
wraps around the protein rather than facing the same way. Candidates are
therefore restricted to a cone about the local outward surface normal. The
half-angle is 120 degrees, which is the smallest value for which the candidate
pool reliably exceeds the footprint size it has to supply: at 105 degrees the
pool has a median of 14 residues on spike and 15 on RSV F, below the 17 needed,
while at 120 degrees it has 22 and 23.

Membership also admits partially buried residues, at RSA >= 0.05 rather than
the 0.25 exposure boundary. Real footprints need it: of the 481 modelled spike
residues antibodies were seen to contact, RSA >= 0.25 retains only 42 % while
RSA >= 0.05 retains 82 %. Seeds, however, must be genuinely exposed, because a
patch should be centred on solvent-facing surface.

Scoring
-------
Patches are scored on conservation and measured accessibility only. The
B-cell propensity scales are deliberately left out: they are statistics of a
sequence window, they have no conformational analogue, and measured against
curated assay data they perform close to chance even at the task they were
built for. Glycan shielding, antigenic drift and sequon content are reported
beside each patch rather than folded in, for the reasons given in
:mod:`episieve.score`.

References
----------
McLellan, J.S. et al. (2013) Structure of RSV fusion glycoprotein trimer bound
    to a prefusion-specific neutralizing antibody. Science 340, 1113-1117.
Beaumont, T. et al. and the site II literature: Johnson, S. et al. (1997)
    Development of a humanized monoclonal antibody (MEDI-493) with potent in
    vitro and in vivo activity against respiratory syncytial virus. J. Infect.
    Dis. 176, 1215-1224.
Lo Conte, L., Chothia, C. & Janin, J. (1999) The atomic structure of
    protein-protein recognition sites. J. Mol. Biol. 285, 2177-2198.
Ponomarenko, J. et al. (2008) ElliPro: a new structure-based tool for the
    prediction of antibody epitopes. BMC Bioinformatics 9, 514.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, List, Optional, Sequence, Tuple

import numpy as np

from .structure import MAX_ASA, NORMAL_NEIGHBOURHOOD, RSA_EXPOSED, outward_normal

if TYPE_CHECKING:  # pragma: no cover - import cycle
    from .conservation import ConservationTrack
    from .glycan import GlycanShield
    from .structure import StructureTrack

# Geometry, from the measured footprints described in the module docstring.
PATCH_RADIUS = 18.0         # A, median centroid-to-edge distance of a footprint
PATCH_SIZE = 17             # residues, median footprint size
PATCH_HALF_ANGLE = 120.0    # degrees about the local outward surface normal
PATCH_MEMBER_RSA = 0.05     # admits the partially buried residues footprints use
PATCH_SEED_RSA = RSA_EXPOSED

# A patch sharing more than this fraction of its residues with a better-scoring
# one is the same site seen from a neighbouring seed, not a second site.
PATCH_MAX_OVERLAP = 0.5

# A seed that cannot supply a full patch is discarded rather than reported as a
# short one. Patch score is an average over members, so a short patch is scored
# over fewer residues and reaches an extreme value more easily: when short
# patches were admitted, score correlated with patch size at r = -0.40 and the
# top decile of a 240-patch spike set averaged 11.4 residues against 16.0
# overall. Holding the size fixed removes that artefact, and a seed with fewer
# than 17 accessible neighbours within a Fab's reach is in any case not a
# plausible footprint centre.


class PatchUnavailable(RuntimeError):
    """Patches need coordinates, and none were available."""


@dataclass
class SurfacePatch:
    """One cap of surface, reported as the sequence segments it spans."""

    seed: int
    residues: Tuple[int, ...]
    segments: Tuple[Tuple[int, int], ...]
    area: float
    conservation: float
    accessibility: float
    rsa: float
    protrusion: float
    composite: float
    shielding: float = 0.0
    drift: float = 0.0
    n_sequons: int = 0
    n_segments: int = 0

    @property
    def label(self) -> str:
        """Segments in the notation antigenic sites are described in."""
        return ", ".join(f"{a}-{b}" if a != b else str(a)
                         for a, b in self.segments)

    def covers(self, start: int, end: int) -> float:
        """Fraction of a stated interval that this patch contains."""
        want = set(range(start, end + 1))
        if not want:
            return 0.0
        return len(want & set(self.residues)) / len(want)

    def jaccard(self, other: "SurfacePatch") -> float:
        a, b = set(self.residues), set(other.residues)
        union = a | b
        return len(a & b) / len(union) if union else 0.0

    def summary(self) -> str:
        return (f"{self.label}  ({len(self.residues)} residues in "
                f"{self.n_segments} segment(s), {self.area:.0f} A2; "
                f"score {self.composite:.3f}, conservation {self.conservation:.3f}, "
                f"RSA {self.rsa:.3f}, shielding {self.shielding:.2f})")


def _segments(residues: Sequence[int]) -> Tuple[Tuple[int, int], ...]:
    """Contiguous runs of a sorted residue list, as inclusive 1-based pairs."""
    out: List[Tuple[int, int]] = []
    for r in sorted(residues):
        if out and r == out[-1][1] + 1:
            out[-1] = (out[-1][0], r)
        else:
            out.append((r, r))
    return tuple(out)


def _absolute_area(sequence: str, rsa: np.ndarray,
                   residues: Sequence[int]) -> float:
    """Solvent accessible area of a residue set, in square angstrom.

    Recovered from the relative value and the per-residue maximum it was
    divided by, so it is the same surface the accessibility term is built on
    rather than a second calculation that might disagree with it.
    """
    total = 0.0
    for r in residues:
        aa = sequence[r - 1] if 1 <= r <= len(sequence) else "X"
        total += float(rsa[r - 1]) * MAX_ASA.get(aa, 200.0)
    return total


def build(sequence: str, cif_text: str, uniprot: str,
          structure: "StructureTrack",
          conservation: "ConservationTrack",
          *,
          shield: Optional["GlycanShield"] = None,
          drift: Optional[np.ndarray] = None,
          accessible: Optional[np.ndarray] = None,
          radius: float = PATCH_RADIUS,
          size: int = PATCH_SIZE,
          half_angle: float = PATCH_HALF_ANGLE,
          member_rsa: float = PATCH_MEMBER_RSA,
          seed_rsa: float = PATCH_SEED_RSA,
          max_overlap: float = PATCH_MAX_OVERLAP,
          limit: Optional[int] = None,
          homology=None) -> "PatchSet":
    """Grow, score and de-duplicate surface patches on a solved structure.

    ``accessible`` is the topology mask: a patch is not reported if its seed
    lies outside the ectodomain, since a site on the cytoplasmic tail is not a
    target whatever its surface looks like.

    Every patch has exactly ``size`` residues; a seed whose neighbourhood
    cannot supply that many is skipped, so that score is never an average over
    a different number of residues from one patch to the next.

    Returns patches sorted by score, with each patch that shares more than
    ``max_overlap`` of its residues with a better-scoring one removed.
    """
    from .structure import residue_geometry

    if structure is None or not structure.modelled.any():
        raise PatchUnavailable("no modelled coordinates for this antigen")

    positions, _, atoms = residue_geometry(sequence, cif_text, uniprot,
                                           homology=homology)
    if not positions:
        raise PatchUnavailable("no residue of the antigen could be mapped")
    cloud = np.asarray(atoms, dtype=float) if atoms else None

    rsa = structure.rsa
    prot = structure.protrusion
    modelled = structure.modelled
    n = len(sequence)

    members = [p for p in sorted(positions)
               if 1 <= p <= n and modelled[p - 1] and rsa[p - 1] >= member_rsa]
    if len(members) < size:
        raise PatchUnavailable(
            f"only {len(members)} modelled surface residue(s); too few for a "
            f"patch of {size}")
    coords = np.array([positions[p][0] for p in members], dtype=float)
    index = np.array(members, dtype=int)

    seeds = [p for p in members if rsa[p - 1] >= seed_rsa
             and (accessible is None or p > len(accessible) or accessible[p - 1])]

    cons = conservation.conservation
    rsa_z = _robust_z(rsa)
    prot_z = _robust_z(prot)
    cos_limit = math.cos(math.radians(half_angle))

    grown: List[SurfacePatch] = []
    for seed in seeds:
        centre = positions[seed][0]
        offset = coords - centre
        dist = np.linalg.norm(offset, axis=1)
        near = dist <= radius
        if near.sum() < size:
            continue
        if half_angle < 180.0:
            normal = outward_normal(centre, cloud, NORMAL_NEIGHBOURHOOD)
            if normal is not None:
                with np.errstate(invalid="ignore", divide="ignore"):
                    cos = (offset @ normal) / np.where(dist > 1e-6, dist, np.inf)
                near = near & ((cos >= cos_limit) | (dist <= 1e-6))
        if near.sum() < size:
            continue

        # The nearest `size` candidates: a paratope buries a roughly constant
        # area, so the count comes from the measurement and the geometry only
        # decides which residues fill it.
        cand = np.flatnonzero(near)
        order = cand[np.argsort(dist[cand], kind="mergesort")][:size]
        residues = tuple(sorted(int(x) for x in index[order]))
        sl = np.array(residues, dtype=int) - 1

        patch = SurfacePatch(
            seed=seed,
            residues=residues,
            segments=_segments(residues),
            area=_absolute_area(sequence, rsa, residues),
            conservation=float(np.clip(cons[sl].mean(), 0.0, 1.0)),
            accessibility=_accessibility(rsa_z[sl], prot_z[sl]),
            rsa=float(np.nanmean(rsa[sl])),
            protrusion=float(np.nanmean(prot[sl])),
            composite=0.0,
            shielding=float(np.asarray(shield.shielding)[sl].mean())
            if shield is not None else 0.0,
            drift=float(np.nanmean(np.asarray(drift)[sl]))
            if drift is not None and len(drift) >= max(residues) else 0.0,
            n_sequons=sum(1 for s in (shield.sites if shield else [])
                          if s.position in residues),
        )
        patch.n_segments = len(patch.segments)
        patch.composite = _composite(patch)
        grown.append(patch)

    if not grown:
        raise PatchUnavailable("no seed grew a patch of usable size")

    grown.sort(key=lambda p: -p.composite)
    kept: List[SurfacePatch] = []
    for patch in grown:
        if any(patch.jaccard(k) > max_overlap for k in kept):
            continue
        kept.append(patch)
        if limit is not None and len(kept) >= limit:
            break
    return PatchSet(patches=kept, pdb_id=structure.record.pdb_id,
                    radius=radius, size=size, half_angle=half_angle,
                    n_seeds=len(seeds), n_grown=len(grown))


def _robust_z(values: np.ndarray) -> np.ndarray:
    from .score import _robust_z as rz
    return rz(values)


def _accessibility(rsa_z: np.ndarray, prot_z: np.ndarray) -> float:
    """The same accessibility term the linear epitopes use, over a patch."""
    from .score import _logistic, _weighted_geometric_mean
    return _weighted_geometric_mean(
        {"rsa": _logistic(float(np.nanmean(rsa_z))),
         "protrusion": _logistic(float(np.nanmean(prot_z)))},
        {"rsa": 0.65, "protrusion": 0.35})


def _composite(patch: SurfacePatch) -> float:
    """Conservation and measured accessibility, as a weighted geometric mean.

    Equal weights, and no propensity term. A conformational patch has no
    sequence window for the propensity scales to act on, and the benchmark
    found them close to chance even on linear peptides, so there is nothing to
    be gained by inventing an analogue. Drift is applied as it is for linear
    epitopes; shielding is reported only.
    """
    from .score import _drift_penalty, _weighted_geometric_mean
    base = _weighted_geometric_mean(
        {"conservation": patch.conservation, "accessibility": patch.accessibility},
        {"conservation": 0.5, "accessibility": 0.5})
    return base * _drift_penalty(patch.drift)


def match(patches: Sequence[SurfacePatch], start: int, end: int
          ) -> Optional[Tuple[int, SurfacePatch, float]]:
    """The patch covering the largest share of a stated interval.

    Returns its rank in the list, the patch and the covered fraction, so that a
    claim of recovering a known antigenic site can be checked rather than
    asserted.
    """
    best: Optional[Tuple[int, SurfacePatch, float]] = None
    for rank, patch in enumerate(patches, start=1):
        frac = patch.covers(start, end)
        if best is None or frac > best[2]:
            best = (rank, patch, frac)
    return best if best and best[2] > 0.0 else None


@dataclass
class PatchSet:
    """Patches for one antigen, with the parameters that produced them."""

    patches: List[SurfacePatch] = field(default_factory=list)
    pdb_id: str = ""
    radius: float = PATCH_RADIUS
    size: int = PATCH_SIZE
    half_angle: float = PATCH_HALF_ANGLE
    n_seeds: int = 0
    n_grown: int = 0

    def __len__(self) -> int:
        return len(self.patches)

    def __iter__(self):
        return iter(self.patches)

    def __getitem__(self, item):
        return self.patches[item]

    def summary(self) -> str:
        if not self.patches:
            return "no conformational patch could be grown"
        sizes = [len(p.residues) for p in self.patches]
        segs = [p.n_segments for p in self.patches]
        return (f"{len(self.patches)} patch(es) on {self.pdb_id.upper()} from "
                f"{self.n_grown} grown over {self.n_seeds} seed(s); "
                f"{int(np.median(sizes))} residues and "
                f"{int(np.median(segs))} segment(s) at the median; "
                f"radius {self.radius:.0f} A, cone {self.half_angle:.0f} deg")
