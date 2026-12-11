# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The drawing, held to the tables it draws and to the page it is for.

A drawing is the one output of this repository a reader cannot check by
reading it: a marker two millimetres from a line asserts a number that
is nowhere in the file. So what is tested here is the path from the
table to the mark, and the properties a reader of the printed page
depends on: that the file carries its author, that no clock reached it,
that the lettering floor holds, and that the same checkout draws the
same bytes twice.

The drawing exists in more than one palette, and every test that reads
an output reads each of them. What is not tested is whether a palette is
good: the record measures how far apart its colours stand and compares
the palettes with each other, and the tests hold the record to that
measurement and the measurement to the definitions it rests on.
"""
import importlib.util
import re
import subprocess
import sys
from decimal import Decimal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episieve import __author__                                 # noqa: E402

OUT = ROOT / "analysis" / "display"
FEATURES = 11
GIVEN = {"bound": "#0CCEFC", "free": "#B29DD9", "predicted": "#FCB08D"}


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


drawn = load("display_fig2", "analysis/display/fig2.py")
PALETTES = sorted(drawn.PALETTES)
each_palette = pytest.mark.parametrize("palette", PALETTES)


def record(palette=None):
    palette = drawn.DEFAULT_PALETTE if palette is None else palette
    return (OUT / drawn.outputs(palette)[2]).read_text(encoding="utf-8")


def rows(name, header):
    return drawn.table(name, header)


def test_the_drawing_asked_for_is_the_one_named_plainly():
    assert drawn.outputs() == ("fig2.png", "fig2.pdf", "fig2.txt")
    assert drawn.outputs("okabe-ito") == (
        "fig2_okabe-ito.png", "fig2_okabe-ito.pdf", "fig2_okabe-ito.txt")
    names = [drawn.outputs(p) for p in PALETTES]
    assert len({n for group in names for n in group}) == 3 * len(PALETTES)


def test_a_palette_nobody_named_stops_the_run():
    with pytest.raises(SystemExit):
        drawn.stem_of("no such palette")


def test_the_given_values_are_held_as_given():
    assert drawn.PALETTES[drawn.DEFAULT_PALETTE] == GIVEN
    text = record()
    for frame, colour in GIVEN.items():
        assert re.search(rf"^\s+{frame}\s+{colour}\s", text, re.M), frame


@each_palette
def test_the_three_outputs_are_here_and_tracked(palette):
    listed = subprocess.run(["git", "ls-files", "-z", "analysis/display"],
                            cwd=ROOT, capture_output=True, check=True)
    tracked = set(listed.stdout.decode().split("\0"))
    for name in drawn.outputs(palette):
        assert (OUT / name).exists(), name
        assert f"analysis/display/{name}" in tracked, name


@each_palette
def test_each_written_file_carries_its_author(palette):
    """The rule this repository already keeps for a figure it writes."""
    image, vector, _ = drawn.outputs(palette)
    pdf = (OUT / vector).read_bytes()
    assert f"/Author ({__author__})".encode() in pdf
    reader = pytest.importorskip("PIL.Image")
    with reader.open(OUT / image) as got:
        assert got.text.get("Author") == __author__


@each_palette
def test_no_clock_reached_the_written_files(palette):
    image, vector, _ = drawn.outputs(palette)
    pdf = (OUT / vector).read_bytes()
    assert b"CreationDate" not in pdf
    assert not re.search(rb"D:20\d{6}", pdf)
    reader = pytest.importorskip("PIL.Image")
    with reader.open(OUT / image) as got:
        assert not [k for k in got.text if "ate" in k]


@each_palette
def test_the_lettering_floor_holds(palette):
    assert drawn.SMALLEST_PT >= 7.0
    assert min(drawn.BODY_PT, drawn.TICK_PT,
               drawn.LETTER_PT) >= drawn.SMALLEST_PT
    assert f"{drawn.SMALLEST_PT:.0f} pt" in record(palette)


def test_the_page_is_a_full_width_one():
    assert drawn.WIDTH_MM > 89.0
    assert f"{drawn.WIDTH_MM:.0f} mm" in record()


def test_every_row_drawn_has_a_name_of_its_own():
    name = drawn.labels()
    for table, header in (("fig2a.tsv", drawn.copied.FIG2A),
                          ("fig2c.tsv", drawn.copied.FIG2C)):
        features = {row["feature"] for row in rows(table, header)}
        assert len(features) == FEATURES
        assert features <= set(name)
    assert len({name[f] for f in name}) == len(name)


def test_a_long_name_is_broken_and_not_shortened():
    for label in drawn.labels().values():
        got = drawn.stacked(label)
        assert got.replace("\n", " ") == label
        assert max(len(line) for line in got.split("\n")) <= len(label)


@each_palette
def test_the_row_order_is_the_bound_reading_descending(palette):
    table = rows("fig2a.tsv", drawn.copied.FIG2A)
    order = drawn.order_of(table)
    bound = {row["feature"]: Decimal(row["increment"]) for row in table
             if row["frame"] == "bound"}
    assert [bound[f] for f in order] == sorted(bound.values(),
                                               reverse=True)
    name = drawn.labels()
    printed = [line.split(None, 1)[1].strip()
               for line in record(palette).splitlines()
               if re.match(r"^\s+\d+\s+\S", line)
               and line.split(None, 1)[1].strip() in set(name.values())]
    assert printed == [name[f] for f in order]


def test_both_interval_plots_are_drawn_on_one_range():
    low, high = drawn.GAIN_RANGE
    for table, header in (("fig2a.tsv", drawn.copied.FIG2A),
                          ("fig2c.tsv", drawn.copied.FIG2C)):
        for row in rows(table, header):
            assert low <= float(row["ci_low"]), row
            assert float(row["ci_high"]) <= high, row
    assert f"[{low}, {high}]" in record()


def test_the_paired_axes_are_one_range_read_off_the_points():
    table = rows("fig2b.tsv", drawn.copied.FIG2B)
    x = [float(row["bound"]) for row in table]
    y = [float(row["free"]) for row in table]
    low, high = drawn.paired_range(x, y)
    least, most = min(x + y), max(x + y)
    clear = drawn.PAIRED_MARGIN * (most - least)
    assert low == pytest.approx(least - clear)
    assert high == pytest.approx(most + clear)
    assert low < least and most < high
    # no wider than the points need: the margin is a small part of them
    assert (high - low) < 1.1 * (most - least)
    text = record()
    assert f"[{low:+.3f}, {high:+.3f}]" in text
    assert f"[{least:+.3f}, {most:+.3f}]" in text


@each_palette
def test_the_record_counts_the_antigens_on_each_side(palette):
    table = rows("fig2b.tsv", drawn.copied.FIG2B)
    higher = sum(1 for r in table
                 if Decimal(r["bound"]) > Decimal(r["free"]))
    lower = sum(1 for r in table
                if Decimal(r["bound"]) < Decimal(r["free"]))
    text = " ".join(record(palette).split())
    assert f"bound reading is the higher {higher}" in text
    assert f"free reading is the higher {lower}" in text
    assert f"antigens drawn {len(table)}" in text


def test_the_band_cuts_are_read_out_of_the_committed_names():
    table = rows("fig2d.tsv", drawn.copied.FIG2D)
    cuts, spans = drawn.edges_of({row["band"] for row in table})
    assert cuts == (1.5, 2.2)
    assert len(spans) == 3
    for band, (low, high) in spans.items():
        for row in table:
            if row["band"] != band:
                continue
            value = float(row["irmsd"])
            assert low is None or value >= low, row
            assert high is None or value < high, row


def test_a_band_name_that_lost_its_cut_stops_the_run():
    with pytest.raises(SystemExit):
        drawn.edges_of({"below 1.5 A", "above 2.2 A"})
    with pytest.raises(SystemExit):
        drawn.edges_of({"below 1.4 A", "1.5 to 2.2 A", "above 2.2 A"})


@each_palette
def test_each_band_mean_is_drawn_across_its_own_cases_only(palette):
    """No bar stands over a stretch of the axis that holds no case."""
    table = rows("fig2d.tsv", drawn.copied.FIG2D)
    cuts, spans = drawn.edges_of({row["band"] for row in table})
    text = record(palette)
    every = [float(row["irmsd"]) for row in table]
    for band, (low, high) in spans.items():
        pick = [row for row in table if row["band"] == band]
        start, stop = drawn.extent_of(pick)
        values = [float(row["irmsd"]) for row in pick]
        assert (start, stop) == (min(values), max(values))
        # inside the band's own cuts, and never out to another band
        assert low is None or start >= low
        assert high is None or stop < high
        mean = sum(Decimal(row["loss"]) for row in pick) / len(pick)
        assert (f"{band:<20} {len(pick):>5}   {mean:+.4f}   "
                f"{start:>8.2f}  {stop:>5.2f}") in text
    first = min(spans, key=lambda b: spans[b][0] is not None)
    last = min(spans, key=lambda b: spans[b][1] is not None)
    assert drawn.extent_of(
        [r for r in table if r["band"] == first])[0] == min(every)
    assert drawn.extent_of(
        [r for r in table if r["band"] == last])[1] == max(every)


@each_palette
def test_the_correlation_is_the_committed_one(palette):
    found = drawn.correlation()
    path, number = found["source"].rsplit(":", 1)
    line = (ROOT / path).read_text(
        encoding="utf-8").splitlines()[int(number) - 1]
    assert line.split()[0] == drawn.SUBJECT
    assert found["rho"] in line
    assert f"[{found['lo']},{found['hi']}]" in line
    assert found["cases"] == str(len(rows("fig2d.tsv",
                                          drawn.copied.FIG2D)))
    assert found["source"] in record(palette)


def test_a_moved_report_stops_the_run(tmp_path):
    moved = tmp_path / "irmsd_confound.txt"
    moved.write_text("nothing here\n", encoding="utf-8")
    with pytest.raises(SystemExit):
        drawn.correlation(moved)
    moved.write_text(drawn.CORRELATION_HEADING + "\n\n  feature\n",
                     encoding="utf-8")
    with pytest.raises(SystemExit):
        drawn.correlation(moved)


@each_palette
def test_each_series_has_a_colour_and_a_shape_of_its_own(palette):
    colour = drawn.PALETTES[palette]
    assert set(colour) == set(drawn.FRAMES) == set(drawn.FRAME_MARKER)
    assert len(set(colour.values())) == len(colour)
    assert len(set(drawn.FRAME_MARKER.values())) == len(drawn.FRAMES)
    for value in colour.values():
        assert re.fullmatch(r"#[0-9A-F]{6}", value), value


def test_the_shapes_are_the_same_in_every_palette():
    """One mapping for all of them, so a palette cannot change a shape."""
    assert [drawn.FRAME_MARKER[f] for f in drawn.FRAMES] == ["o", "s", "^"]


def test_the_simulation_leaves_white_and_blue_where_they_are():
    """What the construction is defined by, and so what checks the copy.

    The rebuilt cone response is chosen so that two colours come through
    unchanged. Constants that had drifted from the published ones would
    move one of them.
    """
    for kind in drawn.REBUILT:
        for rgb in ([1.0, 1.0, 1.0], [0.0, 0.0, 1.0], [0.2, 0.2, 0.2]):
            got = drawn.seen(rgb, kind)
            assert got == pytest.approx(rgb, abs=2e-4), (kind, rgb)


def test_the_simulation_moves_a_colour_the_missing_cone_would_tell():
    red, green = [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]
    for kind in drawn.REBUILT:
        assert drawn.seen(red, kind) != pytest.approx(red, abs=1e-3)
        assert drawn.seen(green, kind) != pytest.approx(green, abs=1e-3)


def test_the_colour_space_stands_on_its_definitions():
    assert drawn.lab([1.0, 1.0, 1.0]) == pytest.approx(
        (100.0, 0.0, 0.0), abs=1e-3)
    assert drawn.lab([0.0, 0.0, 0.0]) == pytest.approx(
        (0.0, 0.0, 0.0), abs=1e-9)
    assert drawn.luminance("#FFFFFF") == pytest.approx(1.0, abs=1e-6)
    assert drawn.luminance("#000000") == 0.0
    assert drawn.on_the_page("#FFFFFF") == pytest.approx(1.0, abs=1e-6)
    assert drawn.on_the_page("#000000") == pytest.approx(21.0)
    assert drawn.apart("#123456", "#123456", "as drawn") == 0.0


def test_greyscale_keeps_the_luminance_and_nothing_else():
    for colour in GIVEN.values():
        grey = drawn.seen(drawn.linear(colour), "greyscale")
        assert len(set(grey)) == 1
        assert grey[0] == pytest.approx(drawn.luminance(colour))
        tone = drawn.lab(grey)
        assert tone[1] == pytest.approx(0.0, abs=1e-3)
        assert tone[2] == pytest.approx(0.0, abs=1e-3)


@each_palette
def test_each_record_prints_the_separation_of_every_palette(palette):
    text = record(palette)
    for which in PALETTES:
        measured = drawn.separation(which)
        for condition in drawn.CONDITIONS:
            row = measured[condition]
            line = (f"    {condition:<12}"
                    f"{row[('bound', 'free')]:>11.1f}"
                    f"{row[('bound', 'predicted')]:>18.1f}"
                    f"{row[('free', 'predicted')]:>17.1f}"
                    f"{min(row.values()):>10.1f}")
            assert line in text, (which, condition)
    assert f"  {palette}  (this drawing)" in text


@each_palette
def test_each_record_reads_its_palette_against_the_others(palette):
    text = " ".join(record(palette).split())
    for sentence in drawn.compared(palette):
        assert " ".join(sentence.split()) in text
    assert " ".join(drawn.PALETTE_NOTE[palette].split()) in text
    assert "No figure is set here for how far apart is far enough" in text
    assert "told apart with no colour at all" in text


def test_the_comparison_is_formed_from_the_measurement():
    for palette in PALETTES:
        for other in PALETTES:
            if other == palette:
                continue
            nearer = [c for c in drawn.CONDITIONS
                      if drawn.closest(palette, c)[1]
                      < drawn.closest(other, c)[1]]
            last = [s for s in drawn.compared(palette)
                    if s.startswith("So against")]
            assert len(last) == len(PALETTES) - 1
            if nearer:
                assert f"{len(nearer)} of the" in last[0]
            else:
                assert "at least as well in every condition" in last[0]


@each_palette
def test_the_record_states_the_choice_of_axis_and_its_ground(palette):
    text = " ".join(record(palette).split())
    assert "Logarithmic, on the distribution" in text
    assert "unchanged by any increasing transform" in text
    assert "is far wider than the one the interval plots" in text


@each_palette
def test_the_record_carries_what_the_text_beside_it_must_say(palette):
    text = " ".join(record(palette).split())
    assert "cluster-robust interval" in text
    assert "none of them is a resampling interval" in text
    assert "after the primary analysis" in text
    assert "is not one quantity in all three frames" in text


@each_palette
def test_the_same_checkout_draws_the_same_bytes(palette, tmp_path):
    drawn.main(["--out", str(tmp_path), "--palette", palette, "--quiet"])
    for name in drawn.outputs(palette):
        assert (tmp_path / name).read_bytes() == (OUT / name).read_bytes()
