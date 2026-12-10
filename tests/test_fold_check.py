# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The detector that says whether a fold boundary leaks.

`analysis/db5/fold_check.py` makes one claim about each incremental fit: that
the unit held out does, or does not, take all of itself with it. A detector
that reports no leakage is worth nothing unless it can be shown to find
leakage that is there, so these tests put leakage in front of it and require
that it say so, and then take the leakage away and require that it stop.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis" / "db5"))

import fold_check                                              # noqa: E402

REPORT = (ROOT / "analysis" / "db5" / "fold_check.txt").read_text()

#: The report wraps its lines, so a phrase that crosses a wrap is matched
#: against the text with its line breaks flattened.
FLAT = re.sub(r"\s+", " ", REPORT)

ANTIGEN_HEAD = ("subset\taccession\tpdb\tchain\tref_pdb\tref_chain\n")
COMPONENT_HEAD = ("case\tarm\tbound_pdb\tbound_chains\tunbound_pdb\t"
                  "unbound_chains\tscop_redundant\n")


def antigens(tmp_path, *rows):
    path = tmp_path / "a.tsv"
    path.write_text(ANTIGEN_HEAD + "".join(r + "\n" for r in rows))
    return path


def components(tmp_path, *rows):
    path = tmp_path / "c.tsv"
    path.write_text(COMPONENT_HEAD + "".join(r + "\n" for r in rows))
    return path


def test_a_unit_that_appears_twice_is_reported_as_leakage(tmp_path):
    got = fold_check.antigen_path(antigens(
        tmp_path,
        "keep\tP1\t1abc\tA\t2def\tB",
        "keep\tP1\t3ghi\tC\t4jkl\tD"), "keep")
    assert got["repeated_units"] == ["P1"]


def test_distinct_units_are_not_reported_as_leakage(tmp_path):
    got = fold_check.antigen_path(antigens(
        tmp_path,
        "keep\tP1\t1abc\tA\t2def\tB",
        "keep\tP2\t3ghi\tC\t4jkl\tD"), "keep")
    assert got["repeated_units"] == []
    assert got["units"] == 2


def test_two_units_on_one_chain_are_reported_apart_from_a_repeat(tmp_path):
    got = fold_check.antigen_path(antigens(
        tmp_path,
        "keep\tP1\t1abc\tA\t2def\tB",
        "keep\tP2\t1abc\tA\t4jkl\tD"), "keep")
    assert got["repeated_units"] == []
    assert got["shared_chain"] == {("1abc", "A"): ["P1", "P2"]}
    assert got["shared_entry"] == {"1abc": ["P1", "P2"]}


def test_two_units_on_different_chains_of_one_entry_share_only_the_entry(
        tmp_path):
    got = fold_check.antigen_path(antigens(
        tmp_path,
        "keep\tP1\t1abc\tA\t2def\tB",
        "keep\tP2\t1abc\tB\t4jkl\tD"), "keep")
    assert got["shared_chain"] == {}
    assert got["shared_entry"] == {"1abc": ["P1", "P2"]}


def test_only_the_named_subset_is_examined(tmp_path):
    got = fold_check.antigen_path(antigens(
        tmp_path,
        "keep\tP1\t1abc\tA\t2def\tB",
        "other\tP1\t3ghi\tC\t4jkl\tD"), "keep")
    assert got["repeated_units"] == [] and got["units"] == 1


def test_a_chain_in_two_cases_is_found(tmp_path):
    got = fold_check.benchmark_path(components(
        tmp_path,
        "X\tmain\t1aaa\tA\t1zzz\tQ\t0",
        "Y\tmain\t2bbb\tB\t1zzz\tQ\t0"), "main")
    assert got["recurring"] == {("unbound", "1zzz", "Q"): ["X", "Y"]}
    assert got["affected"] == ["X", "Y"]
    assert got["linked"] == [["X", "Y"]]
    assert got["alone"] == 0


def test_a_chain_in_one_case_only_is_not_found(tmp_path):
    got = fold_check.benchmark_path(components(
        tmp_path,
        "X\tmain\t1aaa\tA\t1zzz\tQ\t0",
        "Y\tmain\t2bbb\tB\t2zzz\tR\t0"), "main")
    assert got["recurring"] == {}
    assert got["linked"] == []
    assert got["alone"] == 2


def test_a_different_chain_of_the_same_entry_is_not_a_recurrence(tmp_path):
    got = fold_check.benchmark_path(components(
        tmp_path,
        "X\tmain\t1aaa\tA\t1zzz\tQ\t0",
        "Y\tmain\t2bbb\tB\t1zzz\tR\t0"), "main")
    assert got["recurring"] == {}


def test_linked_cases_are_gathered_transitively(tmp_path):
    """A shares a chain with B, B with C: one group of three, not two pairs."""
    got = fold_check.benchmark_path(components(
        tmp_path,
        "A\tmain\t1aaa\tA\t1zzz\tQ\t0",
        "B\tmain\t2bbb\tB\t1zzz\tQ\t0",
        "C\tmain\t2bbb\tB\t3zzz\tS\t0"), "main")
    assert got["linked"] == [["A", "B", "C"]]
    assert got["alone"] == 0


def test_an_entry_code_differing_only_in_case_is_the_same_entry(tmp_path):
    got = fold_check.benchmark_path(components(
        tmp_path,
        "X\tmain\t1AAA\tA\t1ZZZ\tQ\t0",
        "Y\tmain\t2bbb\tB\t1zzz\tQ\t0"), "main")
    assert len(got["recurring"]) == 1


def test_a_multi_letter_chain_field_is_read_one_chain_at_a_time(tmp_path):
    got = fold_check.benchmark_path(components(
        tmp_path,
        "X\tmain\t1aaa\tAB\t1zzz\tQ\t0",
        "Y\tmain\t1aaa\tB\t2zzz\tR\t0"), "main")
    assert got["recurring"] == {("bound", "1aaa", "B"): ["X", "Y"]}


def test_only_the_named_arm_is_examined(tmp_path):
    got = fold_check.benchmark_path(components(
        tmp_path,
        "X\tmain\t1aaa\tA\t1zzz\tQ\t0",
        "Y\tantibody\t2bbb\tB\t1zzz\tQ\t0"), "main")
    assert got["recurring"] == {} and got["cases"] == 1


def test_leakage_anywhere_makes_the_detector_say_so(tmp_path):
    clean_antigen = fold_check.antigen_path(antigens(
        tmp_path, "keep\tP1\t1abc\tA\t2def\tB"), "keep")
    leaking_bench = fold_check.benchmark_path(components(
        tmp_path,
        "X\tmain\t1aaa\tA\t1zzz\tQ\t0",
        "Y\tmain\t2bbb\tB\t1zzz\tQ\t0"), "main")
    assert fold_check.report(clean_antigen, leaking_bench,
                             tmp_path / "r.txt") is True
    text = (tmp_path / "r.txt").read_text()
    assert "THIS IS LEAKAGE" in text
    assert "AT THE UNIT\nTHE DESIGN FIXED, THIS PATH IS CLEAN." in text


def test_no_leakage_anywhere_makes_the_detector_say_that(tmp_path):
    clean_antigen = fold_check.antigen_path(antigens(
        tmp_path, "keep\tP1\t1abc\tA\t2def\tB"), "keep")
    clean_bench = fold_check.benchmark_path(components(
        tmp_path, "X\tmain\t1aaa\tA\t1zzz\tQ\t0"), "main")
    out = tmp_path / "r.txt"
    assert fold_check.report(clean_antigen, clean_bench, out) is False
    text = out.read_text()
    assert "no protein outlives its fold" in re.sub(r"\s+", " ", text)
    assert "THIS IS LEAKAGE" not in text


def test_a_repeated_unit_is_called_leakage_in_the_report(tmp_path):
    leaking = fold_check.antigen_path(antigens(
        tmp_path,
        "keep\tP1\t1abc\tA\t2def\tB",
        "keep\tP1\t3ghi\tC\t4jkl\tD"), "keep")
    clean_bench = fold_check.benchmark_path(components(
        tmp_path, "X\tmain\t1aaa\tA\t1zzz\tQ\t0"), "main")
    out = tmp_path / "r.txt"
    assert fold_check.report(leaking, clean_bench, out) is True
    assert "THIS IS LEAKAGE" in out.read_text()


# --- the committed finding ---------------------------------------------------

def test_the_committed_report_states_that_the_counts_are_a_lower_bound():
    assert "it is a floor" in FLAT
    assert "lower bound" in FLAT
    assert "No identity threshold was applied" in FLAT


def test_the_committed_report_separates_the_design_from_the_code():
    assert "The code does what the design pre-registered" in FLAT
    assert "not a departure from the design" in FLAT


def test_the_committed_report_does_not_excuse_the_finding():
    assert "stated without being used as an excuse" in FLAT
    assert "It does not make the figure out of sample" in FLAT


def test_the_committed_report_found_leakage_on_the_benchmark_path():
    assert "THIS IS LEAKAGE, AND IT IS NOT MARGINAL" in REPORT


def test_the_committed_report_found_the_antigen_path_clean_at_its_unit():
    assert "THIS PATH IS CLEAN" in REPORT
