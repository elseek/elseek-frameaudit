# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Intervals on single readings, checked against what they stand beside.

A post-hoc interval is only safe if the figure it is drawn around is
still the committed one. So the check that matters here is not the
interval's own arithmetic but the agreement of its centre with the
report it was measured against: every row carries the printed figure it
was checked against, and that figure has to be on the line the row
names, in the column the row names.

The arithmetic is pinned too, in the one way that catches a changed
estimator: the half-width of every interval has to be the stored
standard error times the normal quantile the package fixes. A
resampling interval, or one formed at another coverage, would not
satisfy that.
"""
import importlib.util
import sys
from decimal import Decimal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

OUT = ROOT / "analysis" / "display"
Z = Decimal("1.959963985")


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


measured = load("display_intervals", "analysis/display/intervals.py")

COLUMNS = ("table", "feature", "frame", "n", "clusters", "increment",
           "ci_low", "ci_high", "se", "committed", "source")
ROWS = {"fig2a": 33, "fig2c": 22}
FEATURES = 11


def rows(table=None):
    lines = (OUT / "intervals.tsv").read_text(
        encoding="utf-8").splitlines()
    header = tuple(lines[0].split("\t"))
    out = [dict(zip(header, line.split("\t")))
           for line in lines[1:] if line]
    return header, [row for row in out
                    if table is None or row["table"] == table]


def line_of(source):
    path, number = source.rsplit(":", 1)
    text = (ROOT / path).read_text(encoding="utf-8").splitlines()
    return text[int(number) - 1]


def test_the_table_carries_the_columns_it_declares():
    header, _ = rows()
    assert header == COLUMNS
    assert header == measured.COLUMNS


def test_each_half_carries_a_row_for_every_feature_and_reading():
    for table, count in sorted(ROWS.items()):
        _, got = rows(table)
        assert len(got) == count
        assert len({row["feature"] for row in got}) == FEATURES
        assert len({(row["feature"], row["frame"])
                    for row in got}) == count
    _, every = rows()
    assert len(every) == sum(ROWS.values())


def test_every_row_was_checked_against_the_line_it_names():
    _, got = rows()
    for row in got:
        assert row["committed"] in line_of(row["source"]), row
        assert row["feature"] in line_of(row["source"]), row


def test_every_centre_agrees_with_the_committed_figure():
    """The guard the script itself applies, applied again from outside."""
    _, got = rows()
    for row in got:
        here = f"{Decimal(row['increment']):+.4f}"
        assert here == row["committed"], row


def test_the_half_width_is_the_standard_error_the_package_fixes():
    _, got = rows()
    for row in got:
        low, high = Decimal(row["ci_low"]), Decimal(row["ci_high"])
        span = (high - low) / 2
        assert abs(span - Z * Decimal(row["se"])) <= Decimal("0.000002"), (
            row)
        middle = (high + low) / 2
        assert abs(middle - Decimal(row["increment"])) <= Decimal(
            "0.000001"), row


def test_the_unit_counts_say_which_path_a_row_came_from():
    _, frames = rows("fig2a")
    for row in frames:
        assert row["n"] == row["clusters"], row
    _, cases = rows("fig2c")
    for row in cases:
        assert int(row["n"]) > int(row["clusters"]), row


def test_the_subject_stands_on_fewer_units_than_the_other_ten():
    _, cases = rows("fig2c")
    held = {row["feature"]: (row["n"], row["clusters"]) for row in cases}
    assert held["bfactor_z"] == ("328", "177")
    assert {v for k, v in held.items() if k != "bfactor_z"} == {
        ("359", "180")}
    _, frames = rows("fig2a")
    short = {row["feature"] for row in frames if row["clusters"] == "299"}
    assert short == {"hse_up", "hse_down", "hse_discotope2"}


def test_nothing_moved_beyond_the_last_place_the_reports_carry():
    _, got = rows()
    worst, where = measured.moved(
        [tuple(row[name] for name in COLUMNS) for row in got])
    assert worst < Decimal("0.00005"), where


def test_a_centre_that_moved_stops_the_run():
    cell = {"mean": 0.9, "lo": 0.8, "hi": 1.0, "se": 0.05, "n": 303,
            "clusters": 303}
    with pytest.raises(SystemExit):
        measured.checked("fig2a", "cx", "bound", cell, "303", "303",
                         "+0.0034", "somewhere:1")


def test_a_count_that_moved_stops_the_run():
    cell = {"mean": 0.0034, "lo": 0.0, "hi": 0.007, "se": 0.001, "n": 302,
            "clusters": 302}
    with pytest.raises(SystemExit):
        measured.checked("fig2a", "cx", "bound", cell, "303", "303",
                         "+0.0034", "somewhere:1")


def test_the_record_says_the_intervals_are_post_hoc():
    record = " ".join((OUT / "intervals.txt").read_text(
        encoding="utf-8").split())
    assert "READ THIS BEFORE THE FIGURES" in record
    assert "computed after the primary analysis was committed" in record
    assert "an addition to the record and not a revision of it" in record
    assert "No resampling is used anywhere here" in record


def test_the_record_prints_every_interval_it_measured():
    record = (OUT / "intervals.txt").read_text(encoding="utf-8")
    _, got = rows()
    for row in got:
        assert f"[{row['ci_low']}, {row['ci_high']}]" in record, row
