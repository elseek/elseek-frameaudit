# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Conformational patches: geometry, scoring and footprint comparison.

The geometry is exercised against a synthetic structure rather than a
downloaded one, so the tests state what the cone and the radius are supposed
to do instead of asserting whatever a particular PDB entry happens to give.
"""

from __future__ import annotations

import numpy as np
import pytest

from episieve import benchmark as bm, patch as pt
from episieve.conservation import ConservationTrack
from episieve.structure import StructureRecord, StructureTrack

# --- a synthetic slab -----------------------------------------------------
#
# Residues sit on a 6 A grid in three parallel layers 6 A apart, so the slab
# has two faces and an interior. A residue on the top face has its outward
# normal along +z, which makes the bottom face the test case the cone exists
# for: it is 12 A away, inside the 18 A search radius, so a plain distance ball
# admits it, yet it faces the other way and a cone must not.

SPACING = 6.0
GRID = 7            # 7 x 7 per layer
LAYERS = 3
LAYER_GAP = 6.0
PER_LAYER = GRID * GRID


def _slab():
    """Coordinates and the face each residue belongs to."""
    coords, layer = [], []
    for k in range(LAYERS):
        for i in range(GRID):
            for j in range(GRID):
                coords.append((i * SPACING, j * SPACING, -k * LAYER_GAP))
                layer.append(k)
    return np.array(coords, dtype=float), np.array(layer, dtype=int)


def _cif(coords: np.ndarray, uniprot: str = "TEST01") -> str:
    """A minimal mmCIF carrying one alanine per residue and a SIFTS map."""
    atoms = ["loop_", "_atom_site.group_PDB", "_atom_site.id",
             "_atom_site.type_symbol", "_atom_site.label_atom_id",
             "_atom_site.label_alt_id", "_atom_site.label_comp_id",
             "_atom_site.pdbx_PDB_ins_code", "_atom_site.label_asym_id",
             "_atom_site.label_seq_id", "_atom_site.auth_asym_id",
             "_atom_site.auth_seq_id", "_atom_site.Cartn_x",
             "_atom_site.Cartn_y", "_atom_site.Cartn_z",
             "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
             "_atom_site.pdbx_PDB_model_num"]
    n = 0
    # Four heavy atoms per residue, so a neighbourhood reaches the eight atoms
    # outward_normal needs before it will return a direction.
    offsets = ((0.0, 0.0, 0.0), (1.2, 0.0, 0.0), (0.0, 1.2, 0.0), (0.0, 0.0, 1.2))
    names = ("N", "CA", "C", "CB")
    for k, (x, y, z) in enumerate(coords, start=1):
        for name, (dx, dy, dz) in zip(names, offsets):
            n += 1
            atoms.append(f"ATOM {n} C {name} . ALA ? A {k} A {k} "
                         f"{x + dx:.3f} {y + dy:.3f} {z + dz:.3f} 1.00 20.00 1")
    sifts = ["loop_", "_pdbx_sifts_xref_db.asym_id",
             "_pdbx_sifts_xref_db.seq_id", "_pdbx_sifts_xref_db.unp_num",
             "_pdbx_sifts_xref_db.unp_acc"]
    for k in range(1, len(coords) + 1):
        sifts.append(f"A {k} {k} {uniprot}")
    return "data_test\n" + "\n".join(atoms) + "\n" + "\n".join(sifts) + "\n"


def _tracks(n: int, *, rsa: float = 0.6, conservation: float = 0.9):
    record = StructureRecord(pdb_id="test", uniprot="TEST01",
                             title="synthetic plate", method="synthetic",
                             resolution=1.0, conformation="unknown")
    structure = StructureTrack(
        record=record,
        rsa=np.full(n, rsa), protrusion=np.full(n, 1.0),
        bfactor=np.full(n, 20.0), modelled=np.ones(n, dtype=bool))
    cons = ConservationTrack(
        reference_id="ref", reference_seq="A" * n, depth=10,
        effective_depth=10.0, weighting="none",
        entropy=np.zeros(n), conservation=np.full(n, conservation),
        consensus=["A"] * n, consensus_frac=np.ones(n),
        identity=np.ones(n), gap_frac=np.zeros(n), variability=np.zeros(n),
        method="test")
    return structure, cons


@pytest.fixture(scope="module")
def plate():
    coords, layer = _slab()
    n = len(coords)
    structure, cons = _tracks(n)
    patches = pt.build("A" * n, _cif(coords), "TEST01", structure, cons)
    return patches, coords, layer, n


# --- geometry -------------------------------------------------------------

def test_every_patch_holds_exactly_the_measured_footprint_size(plate):
    """A short patch would be scored over fewer residues than the rest."""
    patches, _, _, _ = plate
    assert patches
    assert {len(p.residues) for p in patches} == {pt.PATCH_SIZE}


def test_no_member_lies_beyond_the_search_radius(plate):
    patches, coords, _, _ = plate
    for p in patches:
        centre = coords[p.seed - 1]
        d = np.linalg.norm(coords[np.array(p.residues) - 1] - centre, axis=1)
        assert d.max() <= pt.PATCH_RADIUS + 1e-6


def _reaches_far_face(patches, layer, *, seed_face=0) -> int:
    """Patches seeded on one face that reach the opposite one.

    Counted only for seeds in the interior of the face, where the outward
    normal really is perpendicular to it. At the rim the normal tilts over the
    edge and a patch wrapping round is the right answer, as it would be for an
    antibody binding a rim.
    """
    interior = {i * GRID + j + 1 + seed_face * PER_LAYER
                for i in range(1, GRID - 1) for j in range(1, GRID - 1)}
    far = LAYERS - 1 if seed_face == 0 else 0
    return sum(1 for p in patches if p.seed in interior
               and any(layer[r - 1] == far for r in p.residues))


def test_the_cone_keeps_a_patch_off_the_opposite_face(plate):
    """The far face is 12 A away, inside the radius, and faces the other way."""
    patches, _, layer, _ = plate
    seeded = sum(1 for p in patches
                 if p.seed in {i * GRID + j + 1 for i in range(1, GRID - 1)
                               for j in range(1, GRID - 1)})
    assert seeded >= 3, "nothing was seeded on the interior of the top face"
    assert _reaches_far_face(patches, layer) == 0


def test_a_patch_does_reach_the_layer_just_beneath_its_seed(plate):
    """Footprints include residues one layer down; the cone must not forbid it."""
    patches, _, layer, _ = plate
    assert any(any(layer[r - 1] == 1 for r in p.residues)
               for p in patches if p.seed <= PER_LAYER)


def _knob():
    """A sparse 3 x 3 cap sitting 6 A above a dense 7 x 7 plate.

    The cap cannot supply a full patch on its own, so the rest has to come from
    the plate below. The residues directly underneath the cap are the nearest
    ones but face the other way; the residues further out across the plate are
    further away but face outward with the cap. This is the choice the cone
    exists to make, and a uniformly dense surface never presents it, because
    there the nearest residues are the same-facing ones anyway.
    """
    coords = [(i * SPACING, j * SPACING, 0.0)
              for i in range(2, 5) for j in range(2, 5)]
    plate = [(i * SPACING, j * SPACING, -LAYER_GAP)
             for i in range(GRID) for j in range(GRID)]
    centre = (3 * SPACING, 3 * SPACING)
    return np.array(coords + plate, dtype=float), len(coords), centre


def _under_the_cap(coords, residues, centre, *, within=10.0):
    """Members on the plate that lie all but directly beneath the cap."""
    out = []
    for r in residues:
        x, y, z = coords[r - 1]
        if z < -1.0 and np.hypot(x - centre[0], y - centre[1]) < within:
            out.append(r)
    return out


def test_the_cone_chooses_same_facing_residues_over_nearer_ones():
    coords, n_cap, centre = _knob()
    n = len(coords)
    structure, cons = _tracks(n)
    seed = 5                                     # the middle of the 3 x 3 cap
    with_cone = pt.build("A" * n, _cif(coords), "TEST01", structure, cons,
                         max_overlap=1.0)
    without = pt.build("A" * n, _cif(coords), "TEST01", structure, cons,
                       half_angle=180.0, max_overlap=1.0)
    a = next(p for p in with_cone if p.seed == seed)
    b = next(p for p in without if p.seed == seed)
    # Without the cone the patch fills itself from directly underneath.
    assert _under_the_cap(coords, b.residues, centre)
    # With it, it reaches outward across the plate instead.
    assert not _under_the_cap(coords, a.residues, centre)
    assert set(a.residues) != set(b.residues)


def test_a_buried_residue_is_not_a_seed_but_can_be_a_member():
    """Footprints reach partly buried residues; patch centres should not be."""
    coords, _ = _slab()
    n = len(coords)
    structure, cons = _tracks(n)
    # One residue is left just above the membership floor and far below the
    # seed threshold.
    structure.rsa = structure.rsa.copy()
    structure.rsa[:] = 0.6
    structure.rsa[24] = 0.10
    patches = pt.build("A" * n, _cif(coords), "TEST01", structure, cons)
    assert all(p.seed != 25 for p in patches)
    assert any(25 in p.residues for p in patches)


def test_a_residue_below_the_membership_floor_is_in_no_patch():
    coords, _ = _slab()
    n = len(coords)
    structure, cons = _tracks(n)
    structure.rsa = structure.rsa.copy()
    structure.rsa[24] = 0.01
    patches = pt.build("A" * n, _cif(coords), "TEST01", structure, cons)
    assert all(25 not in p.residues for p in patches)


def test_overlapping_patches_are_reduced_to_one_site(plate):
    patches, _, _, _ = plate
    for i, a in enumerate(patches):
        for b in patches[i + 1:]:
            assert a.jaccard(b) <= pt.PATCH_MAX_OVERLAP


def test_patches_outside_the_ectodomain_are_not_reported():
    coords, _ = _slab()
    n = len(coords)
    structure, cons = _tracks(n)
    accessible = np.zeros(n, dtype=bool)
    accessible[:PER_LAYER] = True            # the top face only
    patches = pt.build("A" * n, _cif(coords), "TEST01", structure, cons,
                       accessible=accessible)
    assert patches
    assert all(p.seed <= PER_LAYER for p in patches)


def test_too_few_surface_residues_is_refused_not_approximated():
    coords, _ = _slab()
    n = len(coords)
    structure, cons = _tracks(n, rsa=0.0)
    with pytest.raises(pt.PatchUnavailable):
        pt.build("A" * n, _cif(coords), "TEST01", structure, cons)


# --- reporting ------------------------------------------------------------

def test_segments_are_reported_the_way_antigenic_sites_are_described():
    assert pt._segments([5, 6, 7, 20, 44, 45]) == ((5, 7), (20, 20), (44, 45))
    p = pt.SurfacePatch(seed=5, residues=(5, 6, 7, 20), segments=((5, 7), (20, 20)),
                        area=0.0, conservation=1.0, accessibility=1.0, rsa=0.5,
                        protrusion=1.0, composite=1.0)
    assert p.label == "5-7, 20"


def test_coverage_is_the_fraction_of_the_stated_interval():
    p = pt.SurfacePatch(seed=10, residues=(10, 11, 12), segments=((10, 12),),
                        area=0.0, conservation=1.0, accessibility=1.0, rsa=0.5,
                        protrusion=1.0, composite=1.0)
    assert p.covers(10, 12) == pytest.approx(1.0)
    assert p.covers(10, 15) == pytest.approx(0.5)
    assert p.covers(40, 50) == pytest.approx(0.0)


def test_match_reports_the_rank_so_recovery_can_be_checked():
    def mk(seed, residues, score):
        return pt.SurfacePatch(seed=seed, residues=tuple(residues),
                               segments=pt._segments(residues), area=0.0,
                               conservation=1.0, accessibility=1.0, rsa=0.5,
                               protrusion=1.0, composite=score)
    patches = [mk(1, range(1, 10), 0.9), mk(50, range(50, 59), 0.5)]
    rank, p, frac = pt.match(patches, 50, 54)
    assert rank == 2 and p.seed == 50 and frac == pytest.approx(1.0)
    assert pt.match(patches, 200, 210) is None


def test_the_patch_score_carries_no_propensity_term(plate):
    """A conformational site has no sequence window for the scales to act on."""
    patches, _, _, _ = plate
    p = patches[0]
    assert p.composite == pytest.approx(pt._composite(p))
    # Only conservation and accessibility enter it, so holding both fixed
    # fixes the score whatever the sequence is.
    import dataclasses
    other = dataclasses.replace(p, drift=0.0)
    assert other.composite == pytest.approx(p.composite, abs=0.05)


def test_the_patch_set_reports_the_parameters_that_made_it(plate):
    patches, _, _, _ = plate
    text = patches.summary()
    assert f"{pt.PATCH_SIZE} residues" in text
    assert "18 A" in text and "120 deg" in text


# --- comparison with antibody footprints ----------------------------------

def _patch(residues, score=0.5):
    return pt.SurfacePatch(seed=min(residues), residues=tuple(sorted(residues)),
                           segments=pt._segments(residues), area=0.0,
                           conservation=1.0, accessibility=1.0, rsa=0.5,
                           protrusion=1.0, composite=score)


def _labels(footprints, length=200):
    count = np.zeros(length, dtype=int)
    touched = np.zeros(length, dtype=bool)
    eps = []
    for f in footprints:
        idx = np.array(f, dtype=int) - 1
        count[idx] += 1
        touched[idx] = True
        eps.append(bm.ContactEpitope(residues=tuple(f), positive=True))
    return bm.ContactLabels(
        uniprot="TEST", length=length, contact_count=count,
        positive=count > 0, negative=~touched, n_epitopes=len(eps),
        epitopes=tuple(eps))


def test_overlap_is_measured_against_one_footprint_at_a_time():
    """The union of many footprints covers the surface and proves nothing."""
    labels = _labels([list(range(1, 11)), list(range(11, 21))])
    # Straddles both footprints: half of each, but identical to neither.
    straddle = _patch(list(range(6, 16)))
    exact = _patch(list(range(1, 11)))
    overlap = bm.patch_overlap([straddle, exact], labels)
    assert overlap[1] == pytest.approx(1.0)
    assert overlap[0] < 0.5


def test_a_patch_touching_no_footprint_scores_zero_overlap():
    labels = _labels([list(range(1, 11))])
    assert bm.patch_overlap([_patch(list(range(100, 110)))], labels)[0] == 0.0


def test_footprints_recorded_as_negative_are_not_targets():
    labels = _labels([list(range(1, 11))])
    labels.epitopes = (bm.ContactEpitope(residues=tuple(range(1, 11)),
                                        positive=False),)
    with pytest.raises(bm.BenchmarkUnavailable):
        bm.patch_overlap([_patch(list(range(1, 11)))], labels)


def test_the_label_derived_control_is_named_as_one():
    labels = _labels([list(range(1, 11))])
    tracks = bm.patch_tracks([_patch(list(range(1, 11)))], labels)
    control = [k for k in tracks if k.startswith("control")]
    assert control == ["control: observed contacts"]


def test_a_degenerate_split_is_refused_rather_than_reported():
    """Every patch a hit, or none, is not a ranking problem."""
    labels = _labels([list(range(1, 11))])
    patches = [_patch(list(range(1, 11))) for _ in range(10)]
    with pytest.raises(bm.BenchmarkUnavailable):
        bm.evaluate_patches(patches, labels, tau=0.3)


def test_the_control_ranks_footprint_overlap_above_the_other_tracks():
    """If it did not, the geometry and the footprint mapping would disagree."""
    labels = _labels([list(range(1, 18)), list(range(60, 77))])
    hits = [_patch(list(range(s, s + 17)), score=0.1)
            for s in (1, 2, 3, 60, 61, 62)]
    misses = [_patch(list(range(s, s + 17)), score=0.9)
              for s in (120, 130, 140, 150, 160, 170)]
    ev = bm.evaluate_patches(hits + misses, labels, tau=0.3)
    assert ev.n_positive == len(hits) and ev.n_negative == len(misses)
    assert ev.get("control: observed contacts")["roc_auc"] == pytest.approx(1.0)
    # The deliberately inverted score must be reported as inverted.
    assert ev.get("patch score (default)")["roc_auc"] == pytest.approx(0.0)
