# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The index that says which output line each stated figure was read from.

A provenance table is worth only what its lookup is worth. If it could not
tell a figure with no source from one with a source, it would report every
figure as sourced and be read as an assurance. These tests take a figure's
source away and require the index to say so, and they require the index to
keep its own file out of the evidence it searches.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))

import cited                                                   # noqa: E402
import claims                                                  # noqa: E402

INDEX = (ROOT / "analysis" / "cited.txt").read_text()
FLAT = re.sub(r"\s+", " ", INDEX)


def doc(tmp_path, *lines):
    path = tmp_path / "d.md"
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")
    return path


def out(tmp_path, name, *lines):
    path = tmp_path / name
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")
    return path


# --- slicing the section ------------------------------------------------------

def test_a_section_runs_from_its_heading_to_the_next_named_one(tmp_path):
    first, last, rows = cited.slice_of(doc(
        tmp_path, "# top", "## wanted", "a 0.123", "## after", "b 0.456"),
        "## wanted", "## after")
    assert (first, last) == (2, 3)
    assert [text for _, text in rows] == ["## wanted", "a 0.123"]


def test_a_section_with_no_end_heading_runs_to_the_file_end(tmp_path):
    _, last, rows = cited.slice_of(doc(
        tmp_path, "## wanted", "a 0.123", "b 0.456"), "## wanted", "## none")
    assert last == 3 and len(rows) == 3


def test_a_missing_heading_stops_the_run_rather_than_being_skipped(tmp_path):
    try:
        cited.slice_of(doc(tmp_path, "## other"), "## wanted", "## after")
    except SystemExit as stop:
        assert "no line opening" in str(stop)
    else:
        raise AssertionError("a missing section was passed over in silence")


# --- which numbers are looked up ---------------------------------------------

def test_the_figures_of_a_line_come_back_in_reading_order():
    got = cited.wanted("| x | 0.671 | 0.579 | 285,473 |")
    assert [written for _, written in got] == ["0.671", "0.579", "285,473"]


def test_a_citation_is_not_looked_up_as_a_figure():
    assert cited.wanted("Blythe and Flower, doi:10.1110/ps.041059505") == []
    assert cited.wanted("a bare registrant 10.3390/vaccines11040810") == []
    assert cited.bibliographic("volume **11**, pages 405 to 412")


def test_a_small_integer_is_not_a_figure_to_place():
    assert cited.wanted("twelve of the 14 sides") == []
    assert [w for _, w in cited.wanted("0.5 in 180 cases")] == ["0.5", "180"]


# --- the lookup itself -------------------------------------------------------

def test_a_figure_is_found_on_the_line_that_holds_it(tmp_path):
    got = cited.index([out(tmp_path, "a.txt", "nothing", "gain +0.0833")])
    assert got["0.0833"] == [(claims.named(tmp_path / "a.txt"), 2)]


def test_a_readable_table_is_offered_before_a_per_side_dump(tmp_path):
    got = cited.index([out(tmp_path, "z.tsv", "0.0833"),
                       out(tmp_path, "a.txt", "0.0833")])
    assert got["0.0833"][0][0].endswith("a.txt")


def test_trailing_zeros_do_not_hide_a_figure(tmp_path):
    got = cited.index([out(tmp_path, "a.txt", "0.43")])
    assert "0.43" in got and got["0.43"]


def test_the_line_carrying_every_figure_of_a_row_is_named(tmp_path):
    found = cited.index([out(tmp_path, "a.txt", "0.1 0.2 0.3", "0.1 0.2")])
    assert cited.common(found, ["0.1", "0.2", "0.3"]) == [
        (claims.named(tmp_path / "a.txt"), 1)]
    assert len(cited.common(found, ["0.1", "0.2"])) == 2


def test_one_figure_alone_is_not_asked_for_a_shared_line(tmp_path):
    found = cited.index([out(tmp_path, "a.txt", "0.1")])
    assert cited.common(found, ["0.1"]) == []


def test_a_figure_no_output_holds_breaks_the_shared_line(tmp_path):
    found = cited.index([out(tmp_path, "a.txt", "0.1 0.2")])
    assert cited.common(found, ["0.1", "0.9"]) == []


# --- what the report does with a figure it cannot place ----------------------

def section(tmp_path, *lines):
    path = doc(tmp_path, "## wanted", *lines)
    first, last, rows = cited.slice_of(path, "## wanted", "## none")
    return [("a section", claims.named(path), first, last, rows)]


def test_a_figure_with_no_source_is_reported_as_a_finding(tmp_path):
    report = tmp_path / "r.txt"
    missing = cited.report(section(tmp_path, "the value is 0.4242"),
                           {}, {}, report)
    assert len(missing) == 1 and missing[0][2] == "0.4242"
    assert "NO OUTPUT LINE AND NO LEDGER ENTRY" in report.read_text()
    assert "figures with neither                        1" \
        in report.read_text()


def test_a_figure_the_ledger_accounts_for_is_not_a_finding(tmp_path):
    report = tmp_path / "r.txt"
    rel = claims.named(tmp_path / "d.md")
    missing = cited.report(section(tmp_path, "the value is 0.4242"), {},
                           {(rel, "0.4242"): "read off the deposited table"},
                           report)
    assert missing == []
    assert "ledger: read off the deposited table" in report.read_text()


def test_a_figure_with_a_source_is_placed_at_its_line(tmp_path):
    report = tmp_path / "r.txt"
    found = cited.index([out(tmp_path, "a.txt", "x", "the gain 0.4242")])
    assert cited.report(section(tmp_path, "the value is 0.4242"),
                        found, {}, report) == []
    assert "a.txt:2" in report.read_text()


# --- the committed index -----------------------------------------------------

def test_the_committed_index_places_every_figure_it_checked():
    assert "figures with neither                        0" in INDEX


def test_the_committed_index_sends_the_headline_row_to_its_own_table():
    assert "analysis/db5/db5_tables.txt:8" in INDEX
    assert "analysis/feat/increment.txt:7" in INDEX


def test_the_committed_index_opens_with_its_own_first_line():
    """The script writes the file, so its summary must not land in it.

    Redirecting the run into its own output truncates the file, lets the
    script rewrite it and then prints the summary over the first line,
    which leaves an index whose opening line is a count.
    """
    assert INDEX.splitlines()[0] == (
        "Where each figure the prose states was read from")


def test_the_committed_index_states_what_a_location_is_not():
    assert "not a proof of where the prose took it from" in FLAT
    assert "the sign is not part of it" in FLAT


def test_the_committed_index_lists_the_lines_it_could_not_gather():
    assert "whose figures are not all on one output line" in FLAT
    assert "a figure the prose rounds" in FLAT


def test_the_index_is_not_evidence_for_the_audit_that_reads_outputs():
    """Its whole content is a copy of the figures it locates."""
    assert claims.CITED in claims.OWN
    assert claims.CITED.exists()
