# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Per-residue feature tables for one antigen chain of a solved entry.

The features are the materials the published epitope predictors are built from,
computed here once per antigen chain so that they can be scored against the
footprint labels on the same residue index. Every one of them is read off the
same coordinate model, so a difference between two features is a difference
between the quantities and not between two pipelines.

Which chains that model holds is the one decision that changes every feature at
once. The antibody is always removed: a feature read with the antibody in place
measures the complex, and the question is what an antibody would have met. The
antigen's own copies within a declared biological assembly are kept, because for
a trimeric glycoprotein the monomer is not a freer state but a state that does
not occur, and a residue buried under the neighbouring subunit is not available
to an antibody in any conformation. The caller supplies that set, because only
the caller knows which chains the assembly records place together.

Residues are indexed by ``label_seq_id``, their own position in the entity
polymer, which is the index the footprint labels use. A gap in the model leaves
a gap in the index rather than shifting everything after it, so two copies of
one chain are directly comparable even when they are modelled to different
extents.
"""
from __future__ import annotations

import io
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import scales as scales_mod
from . import structure as structure_mod
from .benchset import THREE_TO_ONE, entity_positions
from .structure import MAX_ASA

#: Probe radius and sphere sampling, as the footprint reader uses them, so the
#: RSA scored here is the RSA the labels were derived from.
PROBE_RADIUS = 1.40
SASA_POINTS = 100

#: The propensity scales carried into the comparison. Each is a published scale
#: used as an antigenicity feature; the DOIs are recorded in
#: ``docs/feature_survey.md`` beside the structural features.
PROPENSITY = ("parker", "emini", "flexibility",
              "kolaskar_tongaonkar", "chou_fasman_turn")

#: Window lengths the scales were published with. Parker, Emini and
#: Kolaskar-Tongaonkar are defined on a sliding window rather than on a single
#: residue, and scoring them per residue would not be the published quantity.
PROPENSITY_WINDOW = {"parker": 7, "emini": 6, "flexibility": 9,
                     "kolaskar_tongaonkar": 7, "chou_fasman_turn": 7}


class FeatureError(RuntimeError):
    """The entry cannot yield a feature table for the chain asked for."""


@dataclass
class ChainFeatures:
    """One antigen chain's features, on the entity-sequence index."""

    pdb_id: str
    chain: str
    #: Chains present in the coordinate model the features were read from,
    #: the subject chain included.
    present: Tuple[str, ...]
    #: Entity positions, ascending; every array below is in this order.
    positions: Tuple[int, ...]
    #: One-letter residues at those positions, from the entity sequence.
    residues: str
    values: Dict[str, np.ndarray] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.positions)

    def frame(self) -> Dict[int, Dict[str, float]]:
        """The table keyed by entity position, for joining onto labels."""
        return {p: {k: float(v[i]) for k, v in self.values.items()}
                for i, p in enumerate(self.positions)}


def window_mean(values: Sequence[float], width: int) -> np.ndarray:
    """Centred sliding mean, shortened rather than padded at the ends.

    Padding with the scale mean would pull the termini towards the middle of
    the scale and so invent a value; averaging over the residues that exist
    reports the window that exists.
    """
    arr = np.asarray(values, dtype=float)
    if width <= 1 or len(arr) == 0:
        return arr
    half = width // 2
    out = np.empty(len(arr))
    for i in range(len(arr)):
        lo = max(0, i - half)
        hi = min(len(arr), i + half + 1)
        out[i] = float(arr[lo:hi].mean())
    return out


def propensity_tracks(sequence: str) -> Dict[str, np.ndarray]:
    """Each published scale over a sequence, in its own published window."""
    out: Dict[str, np.ndarray] = {}
    for name in PROPENSITY:
        scale = scales_mod.SCALES[name]
        per = [scales_mod.residue_value(scale, a) for a in sequence]
        out[name] = window_mean(per, PROPENSITY_WINDOW.get(name, 1))
    return out


def _model_of(cif_text: str, pdb_id: str, keep: Sequence[str]):
    """A model holding only ``keep``, with the non-polymer residues removed."""
    from Bio.PDB.MMCIFParser import MMCIFParser

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        structure = MMCIFParser(QUIET=True).get_structure(
            pdb_id, io.StringIO(cif_text))
    model = next(iter(structure))
    for chain_id in [c.id for c in model]:
        if chain_id not in keep:
            model.detach_child(chain_id)
    for chain in model:
        for res in [r for r in chain if r.get_resname() not in THREE_TO_ONE]:
            chain.detach_child(res.id)
        for res in chain:
            for atom in [a for a in res if a.element in ("H", "D")]:
                res.detach_child(atom.id)
    return model


def chain_features(cif_text: str, chain_id: str, *,
                   pdb_id: str = "x",
                   keep: Sequence[str] = (),
                   entity_sequence: Optional[str] = None,
                   probe_radius: float = PROBE_RADIUS,
                   n_points: int = SASA_POINTS,
                   hse_radius: float = structure_mod.HSE_RADIUS,
                   cx_radius: float = structure_mod.CX_RADIUS,
                   ) -> ChainFeatures:
    """Every feature for one antigen chain, read off one mmCIF entry.

    ``keep`` names the chains the model retains besides ``chain_id``; pass the
    antigen's own copies within its declared assembly to measure the native
    particle, or nothing to measure the isolated chain. The shape features and
    the neighbour counts see all of them, because a residue under a neighbouring
    subunit is buried in fact; the values returned are the subject chain's.

    The residue index and the coordinate model are taken from the entry; the
    measurement itself is :func:`model_features`, which a caller holding
    coordinates in another format can reach directly.
    """
    keep = tuple(dict.fromkeys([chain_id, *keep]))
    model = _model_of(cif_text, pdb_id, keep)
    index = entity_positions(cif_text).get(chain_id, {})
    if not index:
        raise FeatureError(f"{pdb_id} chain {chain_id} has no entity index")
    return model_features(model, chain_id, index=index, pdb_id=pdb_id,
                          present=keep, entity_sequence=entity_sequence,
                          probe_radius=probe_radius, n_points=n_points,
                          hse_radius=hse_radius, cx_radius=cx_radius)


def model_features(model, chain_id: str, *,
                   index: Dict[Tuple[int, str], int],
                   pdb_id: str = "x",
                   present: Sequence[str] = (),
                   entity_sequence: Optional[str] = None,
                   probe_radius: float = PROBE_RADIUS,
                   n_points: int = SASA_POINTS,
                   hse_radius: float = structure_mod.HSE_RADIUS,
                   cx_radius: float = structure_mod.CX_RADIUS,
                   ) -> ChainFeatures:
    """Every feature for one chain of a model the caller has already reduced.

    The model must hold exactly the chains that are to be seen, with its
    non-polymer residues and its hydrogens already removed, because what the
    model contains is what the shape features and the neighbour counts
    measure. ``index`` maps a residue's (number, insertion code) to its
    position in the sequence the features are reported on; with coordinates
    that carry no entity record, the chain's own modelled order will do, and
    ``entity_sequence`` is then left out so the propensity windows run over
    the residues that exist.

    Separated from :func:`chain_features` so that one implementation serves
    both an mmCIF entry and coordinates that arrive some other way, such as
    the PDB files a published benchmark distributes. A second implementation
    would make a difference between two measurements impossible to attribute.
    """
    from Bio.PDB.SASA import ShrakeRupley

    present = tuple(dict.fromkeys([chain_id, *present]))
    if chain_id not in [c.id for c in model]:
        raise FeatureError(f"{pdb_id} has no chain {chain_id} in the model")

    ShrakeRupley(probe_radius=probe_radius, n_points=n_points).compute(
        model, level="R")

    subject = model[chain_id]
    rows: List[Tuple[int, str, object]] = []
    for res in subject:
        one = THREE_TO_ONE.get(res.get_resname())
        if one is None:
            continue
        pos = index.get((res.id[1], res.id[2]))
        if pos is None:
            continue
        rows.append((pos, one, res))
    rows.sort(key=lambda r: r[0])
    if not rows:
        raise FeatureError(f"{pdb_id} chain {chain_id} has no indexed residue")

    positions = tuple(r[0] for r in rows)
    observed = "".join(r[1] for r in rows)
    residues = [r[2] for r in rows]

    # The shape features are computed over every retained atom, with the
    # subject chain's residues addressed by their atom indices into it. The
    # ellipsoid is therefore the particle's, which is what a protrusion is
    # measured against.
    coords: List[np.ndarray] = []
    groups: List[np.ndarray] = []
    own: Dict[int, int] = {}
    for chain in model:
        for res in chain:
            if res.get_resname() not in THREE_TO_ONE:
                continue
            start = len(coords)
            for atom in res:
                coords.append(atom.coord)
            if chain.id == chain_id:
                own[id(res)] = len(groups)
                groups.append(np.arange(start, len(coords)))
    all_coords = np.asarray(coords, dtype=float)

    order = [own[id(res)] for res in residues]
    pi_all = structure_mod.ellipsoid_protrusion(all_coords, groups)
    cx_all = structure_mod._cx_index(all_coords, groups, radius=cx_radius)
    ellipsoid = np.array([pi_all[i] for i in order])
    cx = np.array([cx_all[i] for i in order])

    # Half-sphere exposure counts the neighbouring C-alphas, so every retained
    # chain's residues have to be in the list queried, not only the subject's.
    neighbours = [res for chain in model for res in chain
                  if res.get_resname() in THREE_TO_ONE]
    up_all, down_all = structure_mod.half_sphere_exposure(
        neighbours, radius=hse_radius)
    at = {id(res): i for i, res in enumerate(neighbours)}
    up = np.array([up_all[at[id(res)]] for res in residues])
    down = np.array([down_all[at[id(res)]] for res in residues])

    rsa = np.array([float(res.sasa) / MAX_ASA[one]
                    for (_, one, res) in rows])

    # The B column is normalised within the chain. The raw value depends on the
    # resolution and on the refinement protocol, so a figure pooled over
    # entries would rank entries rather than residues.
    raw = np.array([float(np.mean([a.get_bfactor() for a in res]))
                    if len(res) else np.nan for res in residues])
    finite = np.isfinite(raw)
    if finite.sum() > 1 and float(raw[finite].std()) > 0:
        bz = (raw - raw[finite].mean()) / raw[finite].std()
    else:
        bz = np.full(len(raw), np.nan)

    values: Dict[str, np.ndarray] = {
        "rsa": rsa,
        "ellipsoid_pi": ellipsoid,
        "cx": cx,
        "hse_up": up,
        "hse_down": down,
        "hse_discotope2": structure_mod.discotope2_hse(up, down),
        "bfactor": raw,
        "bfactor_z": bz,
    }

    # The propensity scales run over the entity sequence, which has no gaps,
    # and are then read at the modelled positions. Running them over the
    # modelled residues instead would slide a window across a chain break.
    sequence = entity_sequence or observed
    if entity_sequence and len(entity_sequence) >= max(positions):
        tracks = propensity_tracks(entity_sequence)
        for name, track in tracks.items():
            values[name] = np.array([track[p - 1] for p in positions])
    else:
        for name, track in propensity_tracks(observed).items():
            values[name] = track

    return ChainFeatures(pdb_id=pdb_id, chain=chain_id, present=present,
                         positions=positions, residues=observed,
                         values=values)
