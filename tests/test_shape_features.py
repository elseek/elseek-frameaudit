# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The two shape features that published predictors score residues with.

ElliPro's ellipsoid protrusion index and Hamelryck's half-sphere exposure are
tested here against properties their source papers state, not against stored
numbers, so that a change of implementation has to keep the definition.
"""

import math

import numpy as np
import pytest

from episieve import structure as st


def _groups(n, per=1):
    return [np.arange(i * per, (i + 1) * per) for i in range(n)]


# --- ellipsoid protrusion index ------------------------------------------

def test_the_outermost_residue_takes_elliPro_s_own_ceiling():
    """ElliPro's example: residues outside the 90% ellipsoid have PI = 0.9."""
    rng = np.random.default_rng(0)
    cloud = rng.normal(size=(600, 3))
    far = np.array([[0.0, 0.0, 40.0]])
    coords = np.vstack([cloud, far])
    pi = st.ellipsoid_protrusion(coords, _groups(len(coords)))
    assert pi[-1] == pytest.approx(0.9)
    assert pi.max() == pytest.approx(0.9)


def test_the_centre_of_the_cloud_is_not_protruding():
    rng = np.random.default_rng(1)
    coords = np.vstack([rng.normal(size=(600, 3)), [[0.0, 0.0, 0.0]]])
    pi = st.ellipsoid_protrusion(coords, _groups(len(coords)))
    assert pi[-1] == pytest.approx(0.0)


def _residues(rng, count=220):
    """A folded chain of residues, each of several heavy atoms.

    The index is read per residue from the centre of mass of its atoms,
    which is what the two tests below turn on, so a cloud of one atom per
    residue is not the shape the measure is used on.
    """
    coords, groups, start, walk = [], [], 0, np.zeros(3)
    for _ in range(count):
        walk = (walk + rng.normal(size=3) * 3.0) * 0.985
        atoms = int(rng.integers(4, 10))
        coords.extend(walk + rng.normal(size=(atoms, 3)) * 1.4)
        groups.append(np.arange(start, start + atoms))
        start += atoms
    return np.asarray(coords, dtype=float), groups


def _moved(coords, rng):
    """The same cloud, turned and carried somewhere else."""
    q = rng.normal(size=4)
    w, x, y, z = q / np.linalg.norm(q)
    rot = np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                    [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                    [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
    return coords @ rot.T + rng.normal(size=3) * 30.0


def test_the_index_does_not_move_when_the_chain_is_rotated_or_shifted():
    """The measure reads the shape, and a rigid motion is not the shape."""
    rng = np.random.default_rng(7)
    coords, groups = _residues(rng)
    base = st.ellipsoid_protrusion(coords, groups)
    turn = np.random.default_rng(123)
    for _ in range(50):
        assert st.ellipsoid_protrusion(_moved(coords, turn), groups) \
            == pytest.approx(base)


def test_one_atom_to_a_residue_can_cross_a_step_and_no_more():
    """Where a residue is a single atom, its radius is one of the sorted ones.

    The index counts the atoms nearer the centre than the residue, and the
    count comes from a search in the sorted radii. A residue of several
    atoms sits at a centre of mass that is no atom's radius, so the search
    falls between two of them and a rigid motion cannot move it. A residue
    of one atom sits exactly on its own radius, where the search is on a
    tie, and the arithmetic of a turned cloud can put it on the other side.
    The count then moves by one atom, which moves the index by at most the
    one step it is floored to. The measure is not used this way here: a
    residue in these structures has four heavy atoms or more.
    """
    rng = np.random.default_rng(2)
    coords = rng.normal(size=(300, 3)) * np.array([4.0, 1.0, 1.0])
    groups = _groups(len(coords))
    base = st.ellipsoid_protrusion(coords, groups)
    turn = np.random.default_rng(99)
    worst = 0.0
    for _ in range(50):
        gap = np.abs(st.ellipsoid_protrusion(_moved(coords, turn), groups) - base)
        worst = max(worst, float(gap.max()))
    assert worst <= 1.0 / st.ELLIPSOID_STEPS + 1e-9


def test_the_ellipsoid_stretches_with_the_shape_so_a_tip_is_not_protruding():
    """This is what separates the index from a distance to the centre.

    A residue at the end of the long axis of an elongated protein is far from
    the centre but lies on the surface, not off it. The ellipsoid follows the
    elongation, so the index does not reward it; a radial measure would.
    """
    rng = np.random.default_rng(3)
    cloud = rng.normal(size=(900, 3)) * np.array([10.0, 1.0, 1.0])
    tip = np.array([[22.0, 0.0, 0.0]])          # on the long axis
    bump = np.array([[0.0, 2.2, 0.0]])          # off the short axis
    coords = np.vstack([cloud, tip, bump])
    pi = st.ellipsoid_protrusion(coords, _groups(len(coords)))

    radial = np.linalg.norm(coords - coords.mean(axis=0), axis=1)
    assert radial[-2] > radial[-1], "the tip is the farther of the two"
    assert pi[-1] >= pi[-2], "yet it is not the more protruding of the two"


def test_a_residue_is_placed_by_its_centre_of_mass_not_its_first_atom():
    """ElliPro's stated modification of Thornton's method."""
    rng = np.random.default_rng(4)
    cloud = rng.normal(size=(400, 3))
    # Two atoms of one residue: one at the centre, one at the edge of the
    # cloud. Neither position is the answer; their midpoint is, and it has to
    # land between the two for the test to be about the centre of mass.
    edge = float(np.percentile(np.linalg.norm(cloud, axis=1), 90))
    coords = np.vstack([cloud, [[0.0, 0.0, 0.0]], [[0.0, 0.0, edge]]])
    whole = st.ellipsoid_protrusion(coords, [np.array([400, 401])])[0]
    inner = st.ellipsoid_protrusion(coords, [np.array([400])])[0]
    outer = st.ellipsoid_protrusion(coords, [np.array([401])])[0]
    assert inner < whole < outer


# --- half-sphere exposure -----------------------------------------------

class _Atom:
    def __init__(self, name, coord, element=None):
        self._name = name
        self.coord = np.array(coord, dtype=float)
        self.element = element or name[0]

    def get_id(self):
        return self._name


class _Residue:
    def __init__(self, name, atoms):
        self._name = name
        self._atoms = {a.get_id(): a for a in atoms}

    def get_resname(self):
        return self._name

    def __iter__(self):
        return iter(self._atoms.values())

    def __getitem__(self, key):
        return self._atoms[key]


def _ala(x, y=0.0, z=0.0):
    """An alanine whose side chain points along +z."""
    return _Residue("ALA", [
        _Atom("N", (x - 1.0, y, z)),
        _Atom("CA", (x, y, z)),
        _Atom("C", (x + 1.0, y, z)),
        _Atom("CB", (x, y, z + 1.5)),
    ])


def test_neighbours_split_by_the_side_chain_direction():
    middle = _ala(0.0)
    above = _ala(0.0, 0.0, 5.0)
    below = _ala(0.0, 0.0, -5.0)
    up, down = st.half_sphere_exposure([middle, above, below], radius=13.0)
    assert (up[0], down[0]) == (1.0, 1.0)

    two_up = [middle, above, _ala(0.0, 2.0, 5.0), below]
    up, down = st.half_sphere_exposure(two_up, radius=13.0)
    assert (up[0], down[0]) == (2.0, 1.0)


def test_the_two_counts_add_up_to_the_neighbours_within_the_radius():
    rng = np.random.default_rng(5)
    residues = [_ala(*rng.normal(scale=6.0, size=3)) for _ in range(40)]
    up, down = st.half_sphere_exposure(residues, radius=10.0)
    ca = np.array([r["CA"].coord for r in residues])
    for i in range(len(residues)):
        d = np.linalg.norm(ca - ca[i], axis=1)
        expected = int(((d <= 10.0).sum()) - 1)
        assert up[i] + down[i] == expected


def test_the_radius_is_the_only_thing_that_limits_the_count():
    far = [_ala(0.0), _ala(0.0, 0.0, 20.0)]
    up, down = st.half_sphere_exposure(far, radius=13.0)
    assert (up[0], down[0]) == (0.0, 0.0)
    up, down = st.half_sphere_exposure(far, radius=25.0)
    assert (up[0], down[0]) == (1.0, 0.0)


def test_glycine_is_given_a_direction_rather_than_dropped():
    gly = _Residue("GLY", [_Atom("N", (-1.0, 0.5, 0.0)),
                           _Atom("CA", (0.0, 0.0, 0.0)),
                           _Atom("C", (1.0, 0.5, 0.0))])
    axis = st._side_chain_direction(gly)
    assert axis is not None
    # The N-CA-C angle opens towards +y, so a C-beta would sit towards -y.
    assert axis[1] < 0
    assert np.linalg.norm(axis) == pytest.approx(1.0)


def test_a_residue_without_a_c_alpha_is_nan_and_not_zero():
    broken = _Residue("ALA", [_Atom("CB", (0.0, 0.0, 0.0))])
    up, down = st.half_sphere_exposure([broken, _ala(0.0, 0.0, 3.0)])
    assert math.isnan(up[0]) and math.isnan(down[0])


def test_the_discotope_2_combination_is_the_published_one():
    """Table S2 of doi:10.1371/journal.pcbi.1002829."""
    up = np.array([4.0, 0.0])
    down = np.array([8.0, 2.0])
    assert st.discotope2_hse(up, down) == pytest.approx([-4.0, -0.5])


def test_the_default_radius_sits_in_discotope_2_s_reported_range():
    assert 12.0 <= st.HSE_RADIUS <= 14.0
