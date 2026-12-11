# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The drawing of the design, held to what it is allowed to show.

This drawing holds no result, and most of what is tested here is that it
cannot come to hold one: that nothing but coordinates reaches its two
structural parts, that the frames are drawn over the shared positions
and no further, that every count is the committed one, and that its
record keeps two deviations apart that are easily run together.

The coordinate files it draws are not committed. A test that needs them
is skipped where they are absent, and every other test reads only what
the repository carries.
"""
import importlib.util
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episieve import __author__                                 # noqa: E402

OUT = ROOT / "analysis" / "display"


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


drawn = load("display_fig1", "analysis/display/fig1.py")
shared = drawn.shared
PALETTES = sorted(shared.PALETTES)
each_palette = pytest.mark.parametrize("palette", PALETTES)
SOURCE = (OUT / "fig1.py").read_text(encoding="utf-8")


def record(palette=None):
    return (OUT / drawn.outputs(palette)[2]).read_text(encoding="utf-8")


def flat(palette=None):
    return " ".join(record(palette).split())


def coordinates_are_here():
    held = all(drawn.chain_file(frame).exists() for frame in drawn.FRAMES)
    return held and drawn.ENTRIES.is_dir()


needs_coordinates = pytest.mark.skipif(
    not coordinates_are_here(),
    reason="the coordinate files are not committed and are not here")


def test_the_drawing_is_named_as_its_neighbour_is():
    assert drawn.outputs() == ("fig1.png", "fig1.pdf", "fig1.txt")
    assert drawn.outputs("light") == (
        "fig1_light.png", "fig1_light.pdf", "fig1_light.txt")


def test_no_drawing_is_left_under_a_name_no_palette_gives():
    expected = {n for p in PALETTES for n in drawn.outputs(p)}
    here = {path.name for path in OUT.glob("fig1*")
            if path.suffix in drawn.SUFFIXES}
    assert here == expected


@each_palette
def test_the_three_outputs_are_here_and_tracked(palette):
    listed = subprocess.run(["git", "ls-files", "-z", "analysis/display"],
                            cwd=ROOT, capture_output=True, check=True)
    tracked = set(listed.stdout.decode().split("\0"))
    for name in drawn.outputs(palette):
        assert (OUT / name).exists(), name
        assert f"analysis/display/{name}" in tracked, name


@each_palette
def test_each_written_file_carries_its_author_and_no_clock(palette):
    image, vector, _ = drawn.outputs(palette)
    pdf = (OUT / vector).read_bytes()
    assert f"/Author ({__author__})".encode() in pdf
    assert b"CreationDate" not in pdf
    assert not re.search(rb"D:20\d{6}", pdf)
    reader = pytest.importorskip("PIL.Image")
    with reader.open(OUT / image) as got:
        assert got.text.get("Author") == __author__
        assert not [k for k in got.text if "ate" in k]


def test_the_page_and_the_lettering_are_the_shared_ones():
    for name in ("WIDTH_MM", "MM", "DPI", "LETTER_PT", "TICK_PT"):
        assert not hasattr(drawn, name), name
    assert drawn.SMALLEST_PT is shared.SMALLEST_PT
    assert drawn.BODY_PT is shared.BODY_PT
    assert shared.SMALLEST_PT >= 7.0
    assert shared.WIDTH_MM > 89.0
    sizes = [float(n) for n in re.findall(r"fontsize=([\d.]+)", SOURCE)]
    assert sizes == [], "a size is written in the script and not read"
    assert set(re.findall(r"fontsize=(\w+)", SOURCE)) <= {
        "SMALLEST_PT", "BODY_PT"}


@each_palette
def test_the_record_carries_the_shared_sections_whole(palette):
    text = record(palette)
    for part in (shared.section(palette), shared.roles(),
                 shared.sizes(drawn.HEIGHT_MM)):
        assert "\n".join(part) in text
    assert all(len(line) <= 80 for line in text.splitlines())


def test_the_frames_take_the_colours_every_drawing_gives_them():
    assert drawn.FRAMES is shared.FRAMES
    assert drawn.FRAME_NAME is shared.FRAME_NAME
    assert "ROLE_COLOUR" in SOURCE
    assert not re.search(r"#[0-9A-Fa-f]{6}\b", SOURCE)


def test_no_role_takes_a_frames_colour_in_any_palette():
    taken = {c.upper() for p in shared.PALETTES.values()
             for c in p.values()}
    assert set(shared.ROLES) == set(shared.ROLE_COLOUR)
    for role, colour in shared.ROLE_COLOUR.items():
        assert colour.upper() not in taken, role


def test_nothing_but_coordinates_reaches_the_structural_parts():
    """No temperature factor, no value and no outcome is read."""
    atoms = drawn.atoms_of.__code__
    assert "60:66" not in SOURCE and "[60:" not in SOURCE
    assert atoms.co_argcount == 1
    for column in ("gain_bound", "gain_free", "gain_predicted", "rank_",
                   "bfactor_z\"]", "_rsa"):
        assert column not in SOURCE, column
    header = (OUT.parent / "feat" / "display_case"
              / "display_case_values.tsv").read_text(
                  encoding="utf-8").splitlines()[0].split("\t")
    read = set(re.findall(r'header\.index\("(\w+)"\)', SOURCE))
    assert read == {"position", "curated", "i_rmsd"}
    assert {"position", "curated"} <= set(header)


def test_every_count_is_the_committed_one_and_the_specified_one():
    held = drawn.counts()
    wanted = {"scored": 1055, "subject": 1054, "paired": 389,
              "three": 303, "arm": 190, "kept": 180, "varying": 177}
    assert {key: value for key, (value, _) in held.items()} == wanted
    text = record()
    for key, (value, where) in held.items():
        name, line = where.rsplit(":", 1)
        source = (ROOT / name).read_text(encoding="utf-8").splitlines()
        assert str(value) in source[int(line) - 1].split(), key
        short = re.escape(where.split("/", 1)[1])
        assert re.search(rf"\s{value}\s+{short}$", text, re.M), key


def test_a_count_that_moved_stops_the_run(monkeypatch):
    moved = tuple((key, value + (key == "three"), path, pattern)
                  for key, value, path, pattern in drawn.SETS)
    monkeypatch.setattr(drawn, "SETS", moved)
    with pytest.raises(SystemExit, match="specified with"):
        drawn.counts()


def test_the_steps_drawn_are_the_sets_read():
    drawn_keys = [key for _, steps in drawn.STREAMS for key, *_ in steps]
    assert drawn_keys == ["scored", "paired", "three",
                          "arm", "kept", "varying"]
    for _, steps in drawn.STREAMS:
        assert steps[0][2] is None
        assert all(why for _, _, why, _ in steps[1:])
        assert not any(re.search(r"\d", f"{what}{why}")
                       for _, what, why, _ in steps)


def test_the_record_states_the_superposition_as_its_source_does():
    said = drawn.case_record()
    text = flat()
    assert f"the alpha carbons of the {said['shared']} positions all " \
           f"three frames hold" in text
    assert f"deviation left, free on bound {said['left']['free']} A" \
        in text
    assert f"deviation left, predicted on bound " \
           f"{said['left']['predicted']} A" in text
    assert said["left"] == {"free": "0.493", "predicted": "0.335"}
    assert said["shared"] == 124


def test_the_two_kinds_of_deviation_are_kept_apart():
    value, where = drawn.interface_displacement()
    assert value == "0.384"
    text = flat()
    assert f"not the interface displacement of this antigen, which is " \
           f"{value} A ({where})" in text
    assert "deviations of a whole-chain superposition" in text
    assert value not in {"0.493", "0.335"}
    for line in record().splitlines():
        if "deviation left" in line:
            assert value not in line


def test_the_record_says_what_is_left_out_and_why():
    text = flat()
    assert "left out of the predicted frame 26, residues 1 to 26" in text
    assert "left out of the bound frame none" in text
    assert "signal peptide" in text
    assert "The temperature-factor column of the three files is not " \
           "drawn" in text


def test_the_record_says_how_the_complex_was_chosen():
    text = flat()
    assert "The only condition was that it reads" in text
    assert "No increment, rank or other outcome was read in choosing " \
           "it" in text
    assert "It is a rotation and not a reflection" in text


def test_a_view_is_a_rotation_that_parts_the_partners():
    numpy = pytest.importorskip("numpy")
    rng = numpy.random.default_rng(7)
    antigen = rng.normal(size=(60, 3)) * (6.0, 4.0, 3.0)
    antibody = rng.normal(size=(50, 3)) * 4.0 + (3.0, 25.0, -8.0)
    epitope = antigen[:6] + (0.0, 0.0, 2.0)
    turn = drawn.view_of(antigen, antibody, epitope)
    assert numpy.allclose(turn @ turn.T, numpy.eye(3), atol=1e-9)
    assert numpy.linalg.det(turn) == pytest.approx(1.0)
    apart = (antigen.mean(axis=0) - antibody.mean(axis=0)) @ turn.T
    assert apart[0] > 0
    assert abs(apart[1]) < 1e-9 and abs(apart[2]) < 1e-9
    facing = (epitope.mean(axis=0) - antigen.mean(axis=0)) @ turn.T
    assert facing[2] >= 0


def test_a_chain_is_not_joined_across_a_gap():
    numpy = pytest.importorskip("numpy")
    spine = numpy.array([[0.0, 0, 0], [3.8, 0, 0], [7.6, 0, 0],
                         [30.0, 0, 0], [33.8, 0, 0]])
    got = drawn.pieces(spine)
    assert [len(part) for part in got] == [3, 2]
    curve = drawn.smooth(got[0])
    assert numpy.allclose(curve[0], spine[0])
    assert numpy.allclose(curve[-1], spine[2])


@needs_coordinates
def test_the_frames_are_drawn_over_the_shared_positions_only():
    found = drawn.gather()
    assert found["span"] == (27, 150)
    assert {len(spine) for spine in found["spines"].values()} == {124}
    assert found["outside"]["predicted"] == list(range(1, 27))
    for frame in ("free", "predicted"):
        assert f"{found['left'][frame]:.3f}" == found["said"]["left"][frame]
    assert len(found["epitope"]) == 16


@needs_coordinates
@each_palette
def test_the_same_checkout_draws_the_same_bytes(palette, tmp_path):
    drawn.main(["--out", str(tmp_path), "--palette", palette, "--quiet"])
    for name in drawn.outputs(palette):
        assert (tmp_path / name).read_bytes() == (OUT / name).read_bytes()


def test_the_key_names_the_parts_and_not_how_they_are_drawn():
    assert shared.ROLE_NAME == {"antigen": "antigen",
                                "antibody": "antibody",
                                "epitope": "epitope"}
    assert "ribbon" not in SOURCE
    assert "ribbon" not in record()


def test_the_labelled_colour_is_measured_against_every_frame():
    for palette in PALETTES:
        got = shared.role_separation(palette)
        assert set(got) == set(shared.CONDITIONS)
        for condition, row in got.items():
            assert set(row) == set(shared.FRAMES)
            for frame, value in row.items():
                assert f"{value:.1f}" in record(), (condition, frame)


def test_the_label_is_stated_as_the_work_defines_it():
    text = flat()
    assert "in contact with the antibody or buried by it" in text
    assert "the footprint of this entry alone" in text
    assert "the union over every entry of an antigen" in text


def test_the_part_states_the_fit_and_never_the_displacement():
    found = {"span": (27, 150), "shared": 124,
             "left": {"free": 0.4931, "predicted": 0.3353}}
    said = drawn.fitted(found)
    assert "superposed on 124 C" in said
    assert "free 0.49" in said and "predicted 0.34" in said
    value, _ = drawn.interface_displacement()
    assert value not in said
    body = SOURCE.split("def record(", 1)[0]
    assert "displaced" not in body.split("def gather(", 1)[0]


def test_the_marks_of_the_second_part_are_in_ink_alone():
    part = SOURCE.split("def frames_part(", 1)[1].split("\ndef ", 1)[0]
    assert "epitope" in part and "ROLE_COLOUR" not in part
    assert "roles[" not in part
    assert "Dots were kept in preference to a bracket" in flat()


def test_a_letter_is_moved_until_no_atom_lies_under_it():
    numpy = pytest.importorskip("numpy")
    discs = numpy.array([[0.0, 0.0], [2.0, 0.0], [4.0, 0.0]])
    radii = numpy.array([1.7, 1.7, 1.7])
    got = drawn.clear_of((0.0, 0.0, 0.0), numpy.array([1.0, 0.0]),
                         discs, radii)
    assert got[0] >= 4.0 + 1.7 + drawn.CLEAR
    assert got[1] == 0.0


def test_the_reason_for_the_colour_claims_only_what_was_measured():
    """The gain is as drawn; the worst case under deficiency is not."""
    purple = shared.nearest(shared.ROLE_COLOUR["epitope"],
                            shared.DEFAULT_PALETTE)
    other = shared.nearest(shared.REST_OF_SET["vermilion"],
                           shared.DEFAULT_PALETTE)
    assert purple["as drawn"] > other["as drawn"]
    text = flat()
    assert (f"vermilion stands {other['as drawn']:.1f} from the nearest "
            f"frame's colour and this colour {purple['as drawn']:.1f}"
            in text)
    assert "That is the whole of the gain" in text
    assert "nothing here says the colour is easier to tell" in text
    assert "never stand in one part" in text


def test_the_rest_of_the_set_is_shown_as_it_measures():
    assert shared.ROLE_COLOUR["epitope"].upper() not in {
        c.upper() for c in shared.REST_OF_SET.values()}
    lines = record().splitlines()
    for palette in PALETTES:
        for name, colour in shared.REST_OF_SET.items():
            got = shared.nearest(colour, palette)
            row = "".join(f"{got[c]:>7.1f}     "
                          for c in shared.ASKED_UNDER).rstrip()
            assert any(line.strip().startswith(name) and row in line
                       for line in lines), (palette, name)
            keeps = min(got.values()) >= shared.ASKED
            assert keeps == (min(got.values()) >= 25.0)
    assert shared.ASKED_UNDER == shared.CONDITIONS[:3]
