# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The record of which publication the docking benchmark is cited as.

A citation record is worth reading only while each line it quotes is
still where it says it is, so that is what is pinned down here: every
quotation of a file in this repository must be found in that file, white
space aside, the committed record must be the one the generator writes
now rather than a stale copy, and a quotation edited away must stop the
run instead of being written around.

The rest is the discipline the record claims for itself. Each work it
names carries a resolvable identifier. The quotations it takes from the
publications are marked as not checkable from here, and no text of a
publication is stored in the repository for them. The one count it makes
is recomputed from the committed per-case table, and the grouping count
is the one the analysis that uses the bands already reports.
"""
import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

DB5 = ROOT / "analysis" / "db5"


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cit = load("db5_citation", "analysis/db5/citation.py")
RECORD = (DB5 / "citation.txt").read_text()
FLAT = cit.flat(RECORD)


def rows_of(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


def test_every_quotation_of_this_repository_is_still_in_its_file():
    missing = [(path, cit.flat(quote)) for path, quote in cit.local()
               if not cit.quoted(path, quote)]
    assert missing == []


def test_the_committed_record_is_what_the_generator_writes_now():
    fresh = "\n".join(cit.report(cit.edges(DB5 / "irmsd_per_case.tsv")))
    assert fresh.rstrip() + "\n" == RECORD


def test_the_record_quotes_each_line_verbatim():
    for _, quote in cit.local():
        assert cit.flat(quote) in FLAT


def test_a_quotation_that_has_been_edited_away_stops_the_run():
    kept = cit.PAGE_LINES
    try:
        cit.PAGE_LINES = (("what the table is",
                           "a line the benchmark page does not carry"),)
        try:
            cit.main([])
        except SystemExit as stop:
            assert "no longer carries" in str(stop)
        else:
            raise AssertionError("a missing quotation did not stop the run")
    finally:
        cit.PAGE_LINES = kept
    assert (DB5 / "citation.txt").read_text() == RECORD


def test_the_page_the_record_reads_is_the_table_of_version_5_5():
    page = (DB5 / "benchmark_page.txt").read_text()
    assert "Table: Protein-Protein Docking Benchmark 5.5" in page
    assert "Table: Protein-Protein Docking Benchmark 5.0" not in page
    assert cit.PAGE == "analysis/db5/benchmark_page.txt"


def test_every_work_the_record_names_carries_a_resolvable_identifier():
    assert len(cit.WORKS) == 8
    for _, who, ids in cit.WORKS:
        assert re.search(r"\bdoi:10\.\d{4}/", ids), ids
        assert re.search(r"\bPMID \d{7,8}\b", ids), ids
        assert re.search(r"\((19|20)\d{2}\)\.$", cit.flat(who)), who
        assert cit.flat(ids) in FLAT


def test_the_two_works_the_page_names_are_the_two_the_documents_cite():
    page = cit.flat((DB5 / "benchmark_page.txt").read_text())
    assert "Updates to the integrated protein-protein interaction" in page
    assert "An Expanded Benchmark for Antibody-Antigen Docking" in page
    for doi in ("10.1016/j.str.2021.01.005", "10.1016/j.jmb.2015.07.016"):
        assert doi in FLAT
        for document in ("docs/db5_design.md", "docs/limits.md"):
            assert doi in (ROOT / document).read_text()


def test_the_sentences_we_quote_are_credited_to_the_edition_that_wrote_them():
    report = cit.flat((DB5 / "irmsd_confound.txt").read_text())
    for quote in cit.OURS:
        assert cit.flat(quote) in report
    read = [where for where, _ in cit.READ]
    assert any("Vreven et al. 2015" in where for where in read)
    assert "version 5.0's sentences, from Vreven et al. 2015" in FLAT
    assert "Both are Vreven et al. 2015's own sentences" in FLAT


def test_each_outside_quotation_is_marked_with_the_record_it_was_read_in():
    """A sentence of a publication carries its source and stays short.

    The record exists to say whom to cite, not to keep other people's
    text, so each quotation names the open record it was read in and is
    a sentence rather than a passage.
    """
    assert "none of them can be checked against a file in this " \
        "repository" in FLAT
    assert len(cit.READ) == 10
    for where, quote in cit.READ:
        assert cit.flat(quote) in FLAT
        assert where in RECORD
        assert re.search(r"PMC\d+", where), where
        assert len(cit.flat(quote)) <= 400, where


def test_the_counts_are_recomputed_from_the_committed_per_case_table():
    rows = rows_of(DB5 / "irmsd_per_case.tsv")
    got = cit.edges(DB5 / "irmsd_per_case.tsv")
    assert got["cases"] == len(rows)
    assert got["on_an_edge"] == sum(
        1 for r in rows if float(r["i_rmsd"]) in (1.5, 2.2))
    assert got["named"] == []
    for value in (got["cases"], got["apart"]):
        assert str(value) in FLAT


def test_the_grouping_count_is_the_one_the_band_analysis_reports():
    got = cit.edges(DB5 / "irmsd_per_case.tsv")
    other = cit.flat((DB5 / "irmsd_confound.txt").read_text())
    assert f"placed differently {got['apart']}" in other


def test_the_record_changes_no_measurement():
    assert "No measurement changes" in FLAT
    assert "leaves every committed figure as it is" in FLAT
