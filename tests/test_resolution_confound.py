# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The check that asks whether resolution explains the displacement gap.

A confounding check that can only come out one way is not a check. The
verdict this script prints is assembled from the figures rather than written
in advance, and the test that matters here is the one that hands it a set
where resolution DOES explain the gap and requires it to say so. The rest
pin down the arithmetic the verdict rests on: which side a sign means, where
a band boundary falls, and that a missing resolution is left missing.
"""
import csv
import gzip
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis" / "feat"))

import resolution_confound as rc                               # noqa: E402

REPORT = (ROOT / "analysis" / "feat" / "resolution_confound.txt").read_text()
FLAT = re.sub(r"\s+", " ", REPORT)


def record(accession, bound, free, gap, method=rc.XRAY, ref_method=rc.XRAY):
    return {"accession": accession, "bound_resolution": bound,
            "free_resolution": free, "bound_method": method,
            "free_method": ref_method,
            rc.GAPS[0][0]: gap, rc.GAPS[1][0]: gap, rc.GAPS[2][0]: gap}


# --- the arithmetic the verdict rests on -------------------------------------

def test_a_negative_difference_means_the_bound_entry_is_better_resolved():
    got = rc.paired([record("P1", 1.8, 2.4, 0.1)])
    assert got[0][1] < 0


def test_a_pair_missing_a_resolution_is_left_out_of_the_paired_set():
    assert rc.paired([record("P1", None, 2.4, 0.1)]) == []
    assert rc.paired([record("P2", 1.8, None, 0.1)]) == []
    assert len(rc.paired([record("P3", 1.8, 2.4, 0.1)])) == 1


def test_the_band_boundaries_are_the_two_the_source_states():
    assert [low for _, low, _ in rc.BANDS] == [None, 1.4, 2.7]
    assert rc.band_of(1.39) == "better than 1.4 A"
    assert rc.band_of(1.4) == "1.4 to 2.7 A"
    assert rc.band_of(2.69) == "1.4 to 2.7 A"
    assert rc.band_of(2.7) == "worse than 2.7 A"


def test_the_gap_is_free_minus_bound_as_the_table_writes_it(tmp_path):
    table = [{"accession": "P1", "auc_bound": "0.30", "auc_free": "0.55",
              "cond_bound": "0.3", "cond_free": "0.5",
              "rho_bound": "-0.2", "rho_free": "0.0"}]
    got = rc.units(table, {"P1": {"resolution": 2.0, "ref_resolution": 2.0,
                                  "method": rc.XRAY, "ref_method": rc.XRAY}})
    assert round(got[0]["AUC (stratified)"], 4) == 0.25


def test_a_rank_interval_on_too_few_units_is_not_invented():
    got = rc.rank_interval([1, 2, 3], [1, 2, 3])
    assert got["lo"] != got["lo"] and got["hi"] != got["hi"]


def test_a_rank_interval_recovers_a_relation_that_is_there():
    got = rc.rank_interval(list(range(40)), list(range(40)))
    assert round(got["rho"], 6) == 1.0 and got["lo"] > 0.9


# --- the verdict has to be able to come out the other way --------------------

def resolution_explains():
    """A set with every reading pointing at a resolution effect.

    The bound entry is the better resolved one on average, the gap falls as
    the bound entry gets worse, and the gap sits where the bound entry is
    better. Unbalanced on purpose: a balanced set has a mean difference of
    zero, which is not one of the three readings pointing anywhere.
    """
    pairs = [record(f"B{i}", 1.6, 2.8, 0.30) for i in range(40)]
    pairs += [record(f"F{i}", 2.4, 2.0, 0.02) for i in range(20)]
    return rc.paired(pairs)


def resolution_does_not_explain():
    """The mirror of it, with the gap where the free entry is better."""
    pairs = [record(f"B{i}", 2.8, 1.6, 0.30) for i in range(40)]
    pairs += [record(f"F{i}", 2.0, 2.4, 0.02) for i in range(20)]
    return rc.paired(pairs)


def call_on(pairs):
    gap = rc.GAPS[0][0]
    rows = [(d, r[gap]) for _, d, r in pairs]
    rho = rc.rank_interval([d for d, _ in rows], [g for _, g in rows])
    mean = rc.interval([d for _, d, _ in pairs],
                       [a for a, _, _ in pairs])["mean"]
    return rc.verdict(pairs, gap, mean, rho, rho)


def test_a_set_where_resolution_explains_the_gap_is_called_that():
    call = call_on(resolution_explains())
    assert call["negative_rho"], call
    assert call["concentrates_where_bound_better"], call
    assert call["explains"] is True


def test_a_set_where_it_does_not_is_called_that():
    call = call_on(resolution_does_not_explain())
    assert call["negative_rho"] is False
    assert call["concentrates_where_bound_better"] is False
    assert call["explains"] is False


def test_the_verdict_counts_the_readings_rather_than_averaging_them():
    """Two of three pointing at the confound is a split, not a verdict."""
    call = call_on(resolution_explains())
    assert call["points_at_the_confound"] == 3
    mixed = rc.verdict(resolution_does_not_explain(), rc.GAPS[0][0], -0.5,
                       {"hi": 0.3}, {"hi": 0.3})
    assert mixed["points_at_the_confound"] == 1 and mixed["explains"] is False


def test_the_written_verdict_follows_the_figures(tmp_path):
    out = tmp_path / "r.txt"
    out.write_text("")
    rc.reading([], resolution_explains(), out)
    text = re.sub(r"\s+", " ", out.read_text())
    assert "THAT IS THE DIRECTION THE CONFOUND REQUIRES" in text
    assert "RESOLUTION EXPLAINS AT LEAST PART OF THE GAP" in text
    assert "RESOLUTION IS NOT WHAT PRODUCES THE GAP" not in text


def test_the_other_written_verdict_follows_the_figures_too(tmp_path):
    out = tmp_path / "r.txt"
    out.write_text("")
    rc.reading([], resolution_does_not_explain(), out)
    text = re.sub(r"\s+", " ", out.read_text())
    assert "RESOLUTION IS NOT WHAT PRODUCES THE GAP" in text
    assert "THAT IS THE DIRECTION THE CONFOUND REQUIRES" not in text


# --- the committed report ----------------------------------------------------

def test_the_committed_report_is_a_confounding_check_and_says_so():
    assert "A CONFOUNDING CHECK, NOT A TEST" in REPORT
    assert "No p value is computed here" in FLAT


def test_the_committed_report_prints_no_p_value():
    assert not re.search(r"\bp\s*[=<]\s*0", REPORT)
    assert "p Holm" not in REPORT
    assert "sign test" not in REPORT


def test_the_committed_report_names_what_it_could_not_collect():
    assert "THE FREE-TEXT REFINEMENT STATISTIC WAS NOT COLLECTED" in REPORT
    assert "THE BENCHMARK'S RESOLUTIONS WERE NOT COLLECTED EITHER" in REPORT
    assert "the benchmark arm of this check is not done" in FLAT


def test_the_committed_report_sources_its_band_boundaries():
    assert "doi:10.1111/j.1742-4658.2007.06178.x" in REPORT
    assert "The bands are not ours" in REPORT
    assert "Neither was chosen by looking at these figures" in FLAT


def test_the_committed_report_cites_why_the_worry_is_published():
    assert "doi:10.1007/s00726-018-2574-y" in REPORT
    assert "doi:10.1107/S2059798321011736" in REPORT


def test_the_committed_report_counts_the_blank_resolutions():
    assert "units missing a resolution on one side" in REPORT
    assert "left blank rather than imputed or dropped" in FLAT


def test_the_committed_report_keeps_microscopy_and_solution_apart():
    assert "both sides X-ray diffraction" in REPORT
    assert "does not mean the same quantity across methods" in FLAT


def test_the_committed_report_says_what_the_other_outcome_would_have_been():
    assert "had it come out the other way" in FLAT
    assert "the direction was not chosen in advance" in FLAT
