# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The drawing, held to the tables it draws and to the page it is for.

A drawing is the one output of this repository a reader cannot check by
reading it: a marker two millimetres from a line asserts a number that
is nowhere in the file. So what is tested here is the path from the
table to the mark, and the properties a reader of the printed page
depends on: that the file carries its author, that no clock reached it,
that the lettering floor holds, and that the same checkout draws the
same bytes twice.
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


def record():
    return (OUT / "fig2.txt").read_text(encoding="utf-8")


def rows(name, header):
    return drawn.table(name, header)


def test_the_three_outputs_are_here_and_tracked():
    listed = subprocess.run(["git", "ls-files", "-z", "analysis/display"],
                            cwd=ROOT, capture_output=True, check=True)
    tracked = set(listed.stdout.decode().split("\0"))
    for name in drawn.OUTPUTS:
        assert (OUT / name).exists(), name
        assert f"analysis/display/{name}" in tracked, name


def test_each_written_file_carries_its_author():
    """The rule this repository already keeps for a figure it writes."""
    pdf = (OUT / "fig2.pdf").read_bytes()
    assert f"/Author ({__author__})".encode() in pdf
    image = pytest.importorskip("PIL.Image")
    with image.open(OUT / "fig2.png") as got:
        assert got.text.get("Author") == __author__


def test_no_clock_reached_the_written_files():
    pdf = (OUT / "fig2.pdf").read_bytes()
    assert b"CreationDate" not in pdf
    assert not re.search(rb"D:20\d{6}", pdf)
    image = pytest.importorskip("PIL.Image")
    with image.open(OUT / "fig2.png") as got:
        assert not [k for k in got.text if "ate" in k]


def test_the_lettering_floor_holds():
    assert drawn.SMALLEST_PT >= 7.0
    assert min(drawn.BODY_PT, drawn.TICK_PT,
               drawn.LETTER_PT) >= drawn.SMALLEST_PT
    assert f"{drawn.SMALLEST_PT:.0f} pt" in record()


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


def test_the_row_order_is_the_bound_reading_descending():
    table = rows("fig2a.tsv", drawn.copied.FIG2A)
    order = drawn.order_of(table)
    bound = {row["feature"]: Decimal(row["increment"]) for row in table
             if row["frame"] == "bound"}
    assert [bound[f] for f in order] == sorted(bound.values(),
                                               reverse=True)
    name = drawn.labels()
    printed = [line.split(None, 1)[1].strip()
               for line in record().splitlines()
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


def test_the_paired_axes_hold_every_antigen_and_are_one_range():
    low, high = drawn.PAIRED_RANGE
    table = rows("fig2b.tsv", drawn.copied.FIG2B)
    for row in table:
        for column in ("bound", "free"):
            assert low <= float(row[column]) <= high, row
    assert high - low > 0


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


def test_the_band_means_in_the_record_are_the_means_of_the_rows():
    table = rows("fig2d.tsv", drawn.copied.FIG2D)
    text = record()
    for band in {row["band"] for row in table}:
        pick = [Decimal(row["loss"]) for row in table
                if row["band"] == band]
        mean = sum(pick) / len(pick)
        assert f"{band:<20} {len(pick):>5}   {mean:+.4f}" in text


def test_the_correlation_is_the_committed_one():
    found = drawn.correlation()
    path, number = found["source"].rsplit(":", 1)
    line = (ROOT / path).read_text(
        encoding="utf-8").splitlines()[int(number) - 1]
    assert line.split()[0] == drawn.SUBJECT
    assert found["rho"] in line
    assert f"[{found['lo']},{found['hi']}]" in line
    assert found["cases"] == str(len(rows("fig2d.tsv",
                                          drawn.copied.FIG2D)))
    assert found["source"] in record()


def test_a_moved_report_stops_the_run(tmp_path):
    moved = tmp_path / "irmsd_confound.txt"
    moved.write_text("nothing here\n", encoding="utf-8")
    with pytest.raises(SystemExit):
        drawn.correlation(moved)
    moved.write_text(drawn.CORRELATION_HEADING + "\n\n  feature\n",
                     encoding="utf-8")
    with pytest.raises(SystemExit):
        drawn.correlation(moved)


def test_each_series_is_separated_twice_over():
    colours = [drawn.FRAME_COLOUR[f] for f in drawn.FRAME_COLOUR]
    markers = [drawn.FRAME_MARKER[f] for f in drawn.FRAME_COLOUR]
    assert len(set(colours)) == len(colours)
    assert len(set(markers)) == len(markers)
    assert set(drawn.FRAME_COLOUR) == set(drawn.FRAME_MARKER)
    lit = sorted(round(drawn.luminance(c), 3) for c in colours)
    assert len(set(lit)) == len(lit)
    assert min(b - a for a, b in zip(lit, lit[1:])) > 0.05


def test_the_record_states_the_choice_of_axis_and_its_ground():
    text = " ".join(record().split())
    assert "Logarithmic, on the distribution" in text
    assert "unchanged by any increasing transform" in text
    assert "not sampled from any published drawing" in text
    assert "Color Universal Design" in text


def test_the_record_carries_what_the_text_beside_it_must_say():
    text = " ".join(record().split())
    assert "cluster-robust interval" in text
    assert "none of them is a resampling interval" in text
    assert "after the primary analysis" in text
    assert "is not one quantity in all three frames" in text


def test_the_same_checkout_draws_the_same_bytes(tmp_path):
    drawn.main(["--out", str(tmp_path), "--quiet"])
    for name in drawn.OUTPUTS:
        assert (tmp_path / name).read_bytes() == (OUT / name).read_bytes()
