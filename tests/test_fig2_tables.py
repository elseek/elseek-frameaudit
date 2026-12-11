# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Four tables assembled for a drawing, checked against their sources.

An assembly has one failure mode a measurement does not: it can be out
of step with what it was copied from, and nothing in it would show
that. So every check below reads the committed source as well as the
assembled table and compares them token for token. Nothing here is
compared by value: a value that was copied is the same string, and a
string is what is checked, because a figure stored at six places and
printed at four can differ in the last place and a comparison by value
would hide the reformatting a comparison by string catches.

Two more things are pinned. The counts have to differ by feature,
because the denominators do; and an interval has to have been measured
on the row it stands in, which is checked against the figure the
interval file says it was measured beside, not merely joined on the
feature's name.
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

OUT = ROOT / "analysis" / "display"


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


built = load("display_fig2_tables", "analysis/display/fig2_tables.py")

ASKED = {
    "fig2a": ("feature", "frame", "n_antigens", "increment", "ci_low",
              "ci_high"),
    "fig2b": ("accession", "bound", "free"),
    "fig2c": ("feature", "frame", "n_cases", "n_sides", "increment",
              "ci_low", "ci_high"),
    "fig2d": ("case", "irmsd", "loss", "band"),
}
EXTRA = {"fig2a": ("source", "ci_source"), "fig2b": ("source",),
         "fig2c": ("source", "ci_source"), "fig2d": ("source",)}
ROWS = {"fig2a": 33, "fig2b": 389, "fig2c": 22, "fig2d": 177}
FEATURES = 11
HALF_SPHERE = ("hse_up", "hse_down", "hse_discotope2")


def read(name):
    """One assembled table: its provenance lines, header and rows."""
    lines = (OUT / f"{name}.tsv").read_text(encoding="utf-8").splitlines()
    note = [line for line in lines if line.startswith("#")]
    body = [line for line in lines if not line.startswith("#")]
    header = tuple(body[0].split("\t"))
    rows = [tuple(line.split("\t")) for line in body[1:] if line]
    return note, header, rows


def keyed(name):
    """The rows of one table, each as a mapping of column to value."""
    _, header, rows = read(name)
    return [dict(zip(header, row)) for row in rows]


def line_of(source):
    """The line a row's source column points at, read from the file."""
    path, number = source.rsplit(":", 1)
    text = (ROOT / path).read_text(encoding="utf-8").splitlines()
    return text[int(number) - 1]


def same(stored, printed, places):
    """Whether a printed figure is the stored one at that precision.

    Compared as decimals rather than by subtraction, because the
    binary difference of two rounded decimals is not the quantity the
    question is about.
    """
    unit = Decimal(1).scaleb(-places) / 2
    return abs(Decimal(stored) - Decimal(printed)) <= unit


@pytest.mark.parametrize("name", sorted(ASKED))
def test_the_asked_for_columns_open_the_table_in_order(name):
    _, header, _ = read(name)
    assert header[:len(ASKED[name])] == ASKED[name]
    assert header[len(ASKED[name]):] == EXTRA[name]


@pytest.mark.parametrize("name", sorted(ROWS))
def test_the_table_holds_the_rows_it_was_asked_for(name):
    _, _, rows = read(name)
    assert len(rows) == ROWS[name]


@pytest.mark.parametrize("name", sorted(ASKED))
def test_every_row_has_a_value_in_every_column(name):
    _, header, rows = read(name)
    for row in rows:
        assert len(row) == len(header)
        for column, value in zip(header, row):
            assert value.strip(), f"{name}: {column} is empty"


@pytest.mark.parametrize("name", ("fig2a", "fig2c"))
def test_the_interval_was_measured_on_the_row_it_stands_in(name):
    held = built.intervals(name)
    for row in keyed(name):
        low, high, committed, n, clusters, source = held[
            (row["feature"], row["frame"])]
        assert (row["ci_low"], row["ci_high"]) == (low, high)
        assert row["ci_source"] == source
        assert committed == row["increment"]
        units = row.get("n_antigens") or row["n_cases"]
        assert units in (n, clusters)


@pytest.mark.parametrize("name", ("fig2a", "fig2c"))
def test_the_interval_covers_the_increment_it_stands_beside(name):
    for row in keyed(name):
        low, high = Decimal(row["ci_low"]), Decimal(row["ci_high"])
        assert low < high, row
        half = Decimal(1).scaleb(-4) / 2
        assert low - half <= Decimal(row["increment"]) <= high + half, row


@pytest.mark.parametrize("name", sorted(ASKED))
def test_the_provenance_block_stands_above_the_header(name):
    lines = (OUT / f"{name}.tsv").read_text(encoding="utf-8").splitlines()
    note = [i for i, line in enumerate(lines) if line.startswith("#")]
    assert note == list(range(len(note))), "a hash line follows the header"
    assert note, "the table carries no provenance"


@pytest.mark.parametrize("name", sorted(ASKED))
def test_every_row_names_a_file_this_repository_tracks(name):
    done = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT,
                          capture_output=True, check=True)
    tracked = set(done.stdout.decode().split("\0"))
    for row in keyed(name):
        path, number = row["source"].rsplit(":", 1)
        assert path in tracked, path
        assert int(number) > 0


def test_fig2a_is_the_side_by_side_table_of_the_committed_report():
    want = {}
    _, body = built.section(built.FRAME_REPORT, built.FRAME_HEADING,
                            built.FRAME_HEADER)
    for number, text in body:
        field = text.split()
        for frame in built.FRAMES:
            want[(field[0], frame)] = (
                field[built.FRAME_AT["n"]], field[built.FRAME_AT[frame]],
                f"{built.rel(built.FRAME_REPORT)}:{number}")
    assert len(want) == FEATURES * len(built.FRAMES)
    for row in keyed("fig2a"):
        got = want.pop((row["feature"], row["frame"]))
        assert (row["n_antigens"], row["increment"], row["source"]) == got
    assert not want


def test_fig2c_is_the_main_arm_of_the_committed_benchmark_table():
    want = {}
    _, body = built.section(built.DB5_REPORT, built.DB5_HEADING,
                            built.DB5_HEADER_OPENS, built.DB5_HEADER_ENDS)
    for number, text in body:
        if "]" not in text:
            break
        head, tail = text.split("]", 1)
        field, count = head.split(), tail.split()
        for reading in built.READINGS:
            want[(field[0], reading)] = (
                count[-3], count[-2], field[built.DB5_AT[reading]],
                f"{built.rel(built.DB5_REPORT)}:{number}")
    assert len(want) == FEATURES * len(built.READINGS)
    for row in keyed("fig2c"):
        got = want.pop((row["feature"], row["frame"]))
        assert (row["n_cases"], row["n_sides"], row["increment"],
                row["source"]) == got
    assert not want


def test_every_increment_stands_on_the_line_its_row_names():
    for name, column in (("fig2a", "increment"), ("fig2c", "increment"),
                         ("fig2b", "bound"), ("fig2b", "free"),
                         ("fig2d", "loss"), ("fig2d", "irmsd")):
        for row in keyed(name):
            assert row[column] in line_of(row["source"]), (
                name, column, row["source"])


def test_fig2b_is_the_paired_measurement_unchanged():
    want = []
    for number, field in built.rows_of(built.PAIRED,
                                       built.PAIRED_HEADER):
        got = dict(zip(built.PAIRED_HEADER, field))
        want.append((got["accession"], got["bound"], got["free"],
                     f"{built.rel(built.PAIRED)}:{number}"))
    _, _, rows = read("fig2b")
    assert rows == want


def test_fig2b_is_not_the_three_frame_pair():
    """The set swapped, and the swap has to be visible in the table.

    The three-frame set's bound and free columns are still committed
    and are a different population. If fig2b reverted to them, the
    accessions would be the 303 of that set and its two columns would
    average to that set's figures, so both are checked.
    """
    held = {row["accession"] for row in keyed("fig2b")}
    assert len(held) == ROWS["fig2b"]
    three = set()
    for _, field in built.rows_of(built.FRAME_ROWS,
                                  built.FRAME_ROWS_HEADER):
        got = dict(zip(built.FRAME_ROWS_HEADER, field))
        if (got["comparison"] == built.SIDE_BY_SIDE
                and got["feature"] == built.SUBJECT):
            three.add(got["antigen"])
    assert len(three) == 303
    assert held != three


def test_fig2d_is_the_committed_per_case_file_unchanged():
    want = []
    for number, field in built.rows_of(built.CASE_ROWS,
                                       built.CASE_ROWS_HEADER):
        got = dict(zip(built.CASE_ROWS_HEADER, field))
        want.append((got["case"], got["i_rmsd"], got["drop"], got["band"],
                     f"{built.rel(built.CASE_ROWS)}:{number}"))
    _, _, rows = read("fig2d")
    assert rows == want


def test_the_antigen_counts_are_not_one_count():
    seen = {}
    for row in keyed("fig2a"):
        seen.setdefault(row["feature"], set()).add(row["n_antigens"])
    for feature, counts in seen.items():
        assert len(counts) == 1, feature
    short = {f for f, c in seen.items() if c == {"299"}}
    assert short == set(HALF_SPHERE)
    assert {next(iter(c)) for f, c in seen.items() if f not in short} == {
        "303"}


def test_the_benchmark_counts_are_not_one_count():
    seen = {}
    for row in keyed("fig2c"):
        seen.setdefault(row["feature"], set()).add(
            (row["n_cases"], row["n_sides"]))
    assert seen[built.SUBJECT] == {("177", "328")}
    rest = {v for f, s in seen.items() if f != built.SUBJECT for v in s}
    assert rest == {("180", "359")}


def test_fig2b_averages_to_the_committed_paired_figures():
    """The means of the two columns are the committed table's own.

    Read out of the report that prints them rather than written here,
    so a report that moved takes this test with it.
    """
    rows = keyed("fig2b")
    assert len(rows) == ROWS["fig2b"]
    measured = load("display_paired_gains",
                    "analysis/display/paired_gains.py")
    want = measured.committed()
    assert want["n"] == str(len(rows))
    for frame in ("bound", "free"):
        total = sum(Decimal(row[frame]) for row in rows)
        assert same(total / len(rows), want[frame], 4), frame


def test_fig2d_averages_to_the_committed_benchmark_estimate():
    """The mean of the per-case losses is the estimate the table prints.

    Checked against the committed difference column and not against
    the difference of the two committed increments. Each of those is
    rounded to four places before the subtraction, and their
    difference is one place out: the estimate was formed before the
    rounding, which is why the file carries it as a column of its own.
    """
    rows = keyed("fig2d")
    total = sum(Decimal(row["loss"]) for row in rows)
    subject = [row for row in keyed("fig2c")
               if row["feature"] == built.SUBJECT]
    assert len(subject) == 2
    field = line_of(subject[0]["source"]).split("]")[0].split()
    assert field[0] == built.SUBJECT
    assert same(total / len(rows), field[built.DB5_AT["drop"]], 4)


def test_fig2d_carries_only_the_bands_the_source_file_carries():
    want = {field[built.CASE_ROWS_HEADER.index("band")]
            for _, field in built.rows_of(built.CASE_ROWS,
                                          built.CASE_ROWS_HEADER)}
    assert {row["band"] for row in keyed("fig2d")} == want
    assert len(want) == 3
    for band in want:
        assert re.fullmatch(r"(below|above) \d\.\d A|"
                            r"\d\.\d to \d\.\d A", band), band


def test_no_table_carries_the_withdrawn_column():
    for name in sorted(ASKED):
        text = (OUT / f"{name}.tsv").read_text(encoding="utf-8")
        assert "of gap" not in text
        assert "%" not in text


def test_the_record_names_every_table_and_its_row_count():
    record = (OUT / "fig2_tables.txt").read_text(encoding="utf-8")
    for name, count in sorted(ROWS.items()):
        assert re.search(rf"^  {name}\s+{count}\s", record,
                         re.MULTILINE), name
    assert "This script copies" in record


def test_the_record_says_which_quantity_the_intervals_are_on():
    record = " ".join((OUT / "fig2_tables.txt").read_text(
        encoding="utf-8").split())
    assert "The interval in fig2a and in fig2c is on a single" in record
    assert "not the quantity either design fixes" in record
    assert "No cell of either table is empty" in record
    assert "fig2b stands on a different and larger set" in record


def test_a_source_whose_heading_moved_stops_the_assembly(monkeypatch):
    monkeypatch.setattr(built, "FRAME_HEADING", "a heading no file has")
    with pytest.raises(SystemExit):
        built.three_frames()


def test_a_source_whose_header_moved_stops_the_assembly(monkeypatch):
    monkeypatch.setattr(built, "DB5_HEADER_ENDS", "columns no table has")
    with pytest.raises(SystemExit):
        built.benchmark()


def test_a_per_unit_file_whose_columns_moved_stops_the_assembly(tmp_path):
    other = tmp_path / "moved.tsv"
    other.write_text("case\tloss\n1A2K_C:AB\t0.1\n", encoding="utf-8")
    with pytest.raises(SystemExit):
        built.rows_of(other, built.CASE_ROWS_HEADER)


def test_the_record_points_only_at_headings_that_stand():
    assert built.quotations() == len(built.ELSEWHERE)
    record = (OUT / "fig2_tables.txt").read_text(encoding="utf-8")
    for heading in built.ELSEWHERE:
        assert heading in " ".join(record.split()), heading


def test_a_heading_the_record_points_at_and_that_moved_stops_the_run(
        tmp_path):
    other = tmp_path / "moved.txt"
    other.write_text("a report with none of those headings\n",
                     encoding="utf-8")
    with pytest.raises(SystemExit):
        built.quotations(other)
