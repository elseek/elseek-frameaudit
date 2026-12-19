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
an output reads each of them. The palettes themselves, the measurement
of how far apart their colours stand and the reason one is used when
none is named are held in `palette.py` and tested beside it; what is
tested here is that this drawing reads them from there and that its
record carries that module's section whole.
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


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


drawn = load("display_fig2", "analysis/display/fig2.py")
shared = drawn.shared
PALETTES = sorted(shared.PALETTES)
each_palette = pytest.mark.parametrize("palette", PALETTES)

#: The drawing library that wrote the committed figures. Nothing in a
#: checkout fixes it: the dependency is stated as a floor, and the fonts a
#: machine has are its own. Bytes are therefore reproduced only where both
#: agree, and where they do not the test says so rather than reporting a
#: difference it was never able to rule out.
DREW_THEM = "3.11.2"


def drawing_library():
    import matplotlib
    return matplotlib.__version__


same_library = pytest.mark.skipif(
    drawing_library() != DREW_THEM,
    reason=f"the committed drawings were written by matplotlib {DREW_THEM}, "
           f"this is {drawing_library()}")


def record(palette=None):
    return (OUT / drawn.outputs(palette)[2]).read_text(encoding="utf-8")


def rows(name, header):
    return drawn.table(name, header)


def test_the_drawing_asked_for_is_the_one_named_plainly():
    assert drawn.outputs() == ("fig2.png", "fig2.pdf", "fig2.txt")
    assert drawn.outputs(shared.DEFAULT_PALETTE) == drawn.outputs()
    assert drawn.outputs("light") == (
        "fig2_light.png", "fig2_light.pdf", "fig2_light.txt")
    names = [drawn.outputs(p) for p in PALETTES]
    assert len({n for group in names for n in group}) == 3 * len(PALETTES)


def test_the_plain_name_is_the_palette_used_when_none_is_named():
    text = record()
    assert f"palette named \"{shared.DEFAULT_PALETTE}\"" in " ".join(
        text.split())
    for frame, colour in shared.colours().items():
        assert re.search(rf"^\s+{frame}\s+{colour}\s", text, re.M), frame


def test_no_drawing_is_left_under_a_name_no_palette_gives():
    """A renamed palette must not leave its old files behind."""
    expected = {n for p in PALETTES for n in drawn.outputs(p)}
    here = {path.name for path in OUT.glob("fig2*")
            if path.suffix in drawn.SUFFIXES
            and not path.name.startswith("fig2_tables")}
    assert here == expected


def test_the_encoding_is_read_from_the_shared_module():
    assert drawn.FRAMES is shared.FRAMES
    assert drawn.FRAME_MARKER is shared.FRAME_MARKER
    assert drawn.FRAME_NAME is shared.FRAME_NAME
    assert drawn.INK is shared.INK
    for name in ("PALETTES", "DEFAULT_PALETTE", "separation", "seen"):
        assert not hasattr(drawn, name), name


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
def test_each_record_carries_the_shared_section_whole(palette):
    text = record(palette)
    section = "\n".join(shared.section(palette))
    assert section in text
    assert "Why this palette" in text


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


@same_library
@each_palette
def test_the_same_checkout_draws_the_same_bytes(palette, tmp_path):
    """The same library and the same fonts draw the same file, to the byte."""
    drawn.main(["--out", str(tmp_path), "--palette", palette, "--quiet"])
    for name in drawn.outputs(palette):
        assert (tmp_path / name).read_bytes() == (OUT / name).read_bytes()
