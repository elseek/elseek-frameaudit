# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The encoding every drawing shares, and the measurement it was chosen on.

Two things are held here. The first is that there is one encoding: a
frame has one colour and one shape, whichever drawing it is in, and a
drawing script that kept its own copy would be free to drift from it.
The second is that the choice of palette rests on figures, so the
figures have to be right and the sentences that give the reason have to
be the figures' own. The colour arithmetic is tested against the
definitions it is built from, and the simulation against the property
that defines its construction.
"""
import importlib.util
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

DISPLAY = ROOT / "analysis" / "display"


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


shared = load("display_palette", "analysis/display/palette.py")
NAMES = sorted(shared.PALETTES)
each_palette = pytest.mark.parametrize("palette", NAMES)


def test_the_palette_used_when_none_is_named():
    assert shared.DEFAULT_PALETTE == "okabe-ito"
    assert shared.colours() == shared.PALETTES["okabe-ito"]
    assert shared.colours() == {"bound": "#0072B2", "free": "#E69F00",
                                "predicted": "#009E73"}


def test_the_alternative_is_kept_as_it_was_given():
    assert shared.PALETTES["light"] == {
        "bound": "#0CCEFC", "free": "#B29DD9", "predicted": "#FCB08D"}


def test_a_drawing_is_named_by_its_palette():
    assert shared.stem_of("fig2") == "fig2"
    assert shared.stem_of("fig2", "okabe-ito") == "fig2"
    assert shared.stem_of("fig2", "light") == "fig2_light"
    assert shared.stem_of("fig9", "light") == "fig9_light"
    stems = [shared.stem_of("x", name) for name in NAMES]
    assert len(set(stems)) == len(NAMES)


def test_a_palette_nobody_named_stops_the_run():
    with pytest.raises(SystemExit):
        shared.stem_of("fig2", "no such palette")
    with pytest.raises(SystemExit):
        shared.colours("no such palette")
    with pytest.raises(SystemExit):
        shared.section("no such palette")


@each_palette
def test_each_frame_has_a_colour_and_a_shape_of_its_own(palette):
    colour = shared.PALETTES[palette]
    assert set(colour) == set(shared.FRAMES) == set(shared.FRAME_MARKER)
    assert set(shared.FRAMES) == set(shared.FRAME_NAME)
    assert len(set(colour.values())) == len(colour)
    for value in colour.values():
        assert re.fullmatch(r"#[0-9A-F]{6}", value), value


def test_the_shapes_are_the_same_in_every_palette():
    """One mapping for all of them, so a palette cannot change a shape."""
    assert [shared.FRAME_MARKER[f] for f in shared.FRAMES] == [
        "o", "s", "^"]
    assert len(set(shared.FRAME_MARKER.values())) == len(shared.FRAMES)


def test_no_drawing_script_keeps_an_encoding_of_its_own():
    """A hex colour in a drawing script is a second copy of the palette."""
    for path in sorted(DISPLAY.glob("fig*.py")):
        if path.name.endswith("_tables.py"):
            continue
        text = path.read_text(encoding="utf-8")
        assert not re.findall(r"#[0-9A-Fa-f]{6}\b", text), path.name
        assert "palette.py" in text, path.name


def test_the_simulation_leaves_white_and_blue_where_they_are():
    """What the construction is defined by, and so what checks the copy.

    The rebuilt cone response is chosen so that two colours come through
    unchanged. Constants that had drifted from the published ones would
    move one of them.
    """
    for kind in shared.REBUILT:
        for rgb in ([1.0, 1.0, 1.0], [0.0, 0.0, 1.0], [0.2, 0.2, 0.2]):
            got = shared.seen(rgb, kind)
            assert got == pytest.approx(rgb, abs=2e-4), (kind, rgb)


def test_the_simulation_moves_a_colour_the_missing_cone_would_tell():
    red, green = [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]
    for kind in shared.REBUILT:
        assert shared.seen(red, kind) != pytest.approx(red, abs=1e-3)
        assert shared.seen(green, kind) != pytest.approx(green, abs=1e-3)


def test_the_colour_space_stands_on_its_definitions():
    assert shared.lab([1.0, 1.0, 1.0]) == pytest.approx(
        (100.0, 0.0, 0.0), abs=1e-3)
    assert shared.lab([0.0, 0.0, 0.0]) == pytest.approx(
        (0.0, 0.0, 0.0), abs=1e-9)
    assert shared.luminance("#FFFFFF") == pytest.approx(1.0, abs=1e-6)
    assert shared.luminance("#000000") == 0.0
    assert shared.on_the_page("#FFFFFF") == pytest.approx(1.0, abs=1e-6)
    assert shared.on_the_page("#000000") == pytest.approx(21.0)
    assert shared.apart("#123456", "#123456", "as drawn") == 0.0


@each_palette
def test_greyscale_keeps_the_luminance_and_nothing_else(palette):
    for colour in shared.PALETTES[palette].values():
        grey = shared.seen(shared.linear(colour), "greyscale")
        assert len(set(grey)) == 1
        assert grey[0] == pytest.approx(shared.luminance(colour))
        tone = shared.lab(grey)
        assert tone[1] == pytest.approx(0.0, abs=1e-3)
        assert tone[2] == pytest.approx(0.0, abs=1e-3)


@each_palette
def test_the_separation_covers_every_pair_under_every_condition(palette):
    measured = shared.separation(palette)
    assert tuple(measured) == shared.CONDITIONS
    for row in measured.values():
        assert set(row) == {("bound", "free"), ("bound", "predicted"),
                            ("free", "predicted")}
        assert all(value > 0 for value in row.values())


def test_the_comparison_is_formed_from_the_measurement():
    for palette in NAMES:
        for other in NAMES:
            if other == palette:
                continue
            nearer = [c for c in shared.CONDITIONS
                      if shared.closest(palette, c)[1]
                      < shared.closest(other, c)[1]]
            last = [s for s in shared.compared(palette)
                    if s.startswith("So against")]
            assert len(last) == len(NAMES) - 1
            if nearer:
                assert f"{len(nearer)} of the" in last[0]
            else:
                assert "at least as well in every condition" in last[0]


def test_the_reason_quotes_the_figures_that_decided_it():
    """The two figures the choice turned on, read from the table itself."""
    was = shared.separation("light")
    now = shared.separation(shared.DEFAULT_PALETTE)
    text = " ".join(" ".join(shared.decided()).split())
    central, greys = ("bound", "free"), ("bound", "predicted")
    for held in (was, now):
        assert f"{held['protan'][central]:.1f}" in text
        assert f"{held['deutan'][central]:.1f}" in text
        assert f"{held['greyscale'][greys]:.1f}" in text
    assert f"from {was['as drawn'][central]:.1f} as drawn" in text
    assert "the measurement reversed it" in text
    assert "none was changed to fit the choice" in text


def test_the_reason_holds_on_the_figures_it_quotes():
    """If the palettes ever change, the stated reason has to stay true."""
    was = shared.separation("light")
    now = shared.separation(shared.DEFAULT_PALETTE)
    central, greys = ("bound", "free"), ("bound", "predicted")
    for kind in ("protan", "deutan"):
        assert was[kind][central] < was["as drawn"][central]
        assert was[kind][central] < now[kind][central]
    assert was["greyscale"][greys] < now["greyscale"][greys]


@each_palette
def test_the_section_a_record_carries_is_whole(palette):
    lines = shared.section(palette)
    text = " ".join(" ".join(lines).split())
    assert lines[0] == "The colours and the marker shapes"
    assert f"palette named \"{palette}\"" in text
    assert " ".join(shared.PALETTE_NOTE[palette].split()) in text
    for sentence in shared.decided() + tuple(shared.compared(palette)):
        assert " ".join(sentence.split()) in text
    assert "No figure is set here for how far apart is far enough" in text
    assert "told apart with no colour at all" in text
    joined = "\n".join(lines)
    assert f"  {palette}  (this drawing)" in joined
    for which in NAMES:
        measured = shared.separation(which)
        for condition in shared.CONDITIONS:
            row = measured[condition]
            line = (f"    {condition:<12}"
                    f"{row[('bound', 'free')]:>11.1f}"
                    f"{row[('bound', 'predicted')]:>18.1f}"
                    f"{row[('free', 'predicted')]:>17.1f}"
                    f"{min(row.values()):>10.1f}")
            assert line in joined, (which, condition)
    assert max(len(line) for line in lines) <= 80
