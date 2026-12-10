# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The guards that keep a reproduction check from reporting itself as passed.

`analysis/rescore/scannet.py` had one claim to defend: a run that loads the
wrong model fails instead of returning a number. The three drivers tested here
have a different one. Each compares a figure we computed against a figure
somebody published, and each decides, in code, whether the comparison passed.
A driver like that fails in exactly three ways, and these tests put all three
under the conditions meant to catch them.

It can carry the wrong published figure, so the comparison is against a number
the article does not print. It can apply the wrong tolerance, or one invented
after the figures were read. And it can call a miss a pass. The first is
tested by reading the published figures back out of the document that recorded
them and out of the committed reports, so a typo in one place contradicts the
other. The second is tested against the bands written in the design. The third
is tested by handing the reporting code a fabricated result that misses, and
requiring that what it writes says so.

Two smaller properties are tested because they were deliberate and would be
easy to lose. The overlap counter reads only identifier columns of our own
table, never a measured one, so the overlap is countable by someone who has
not seen a result; a table whose result columns hold nonsense must still
count. And the featurisation driver's descriptive precision cutoff must not
be able to affect any verdict.

None of these tests needs the external method, its weights or a tensor
library. That is on purpose: a test that cannot run without a checkout nobody
else has is not a test anyone else can run.
"""
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis" / "rescore"))

import graphppis                                               # noqa: E402
import graphppis_featurisation as featurisation                # noqa: E402
import graphppis_overlap as overlap                            # noqa: E402

DESIGN = (ROOT / "docs" / "rescore_design.md").read_text()
TARGETS = (ROOT / "docs" / "reproduction_targets.md").read_text()
REPRODUCTION = (ROOT / "analysis" / "rescore"
                / "graphppis_reproduction.txt").read_text()
FEATURISATION = (ROOT / "analysis" / "rescore"
                 / "graphppis_featurisation.txt").read_text()
OVERLAP = (ROOT / "analysis" / "rescore" / "graphppis_overlap.txt").read_text()

#: The design wraps its sentences and sets the tolerance in a block quotation,
#: so a phrase is matched against the text with the quotation markers removed
#: and the line breaks flattened, rather than against the raw file.
FLAT = re.sub(r"\s+", " ",
              re.sub(r"(?m)^>\s?", "", DESIGN))


def found_for(rows, chosen=None):
    """A result object of the shape the reporting code consumes."""
    return {
        "held": rows, "per_set": rows,
        "chosen": chosen or {"fast": 0.24, "full": 0.18},
        "versions": {"python": "x", "torch": "x", "numpy": "x",
                     "pandas": "x", "scikit-learn": "x", "scipy": "x"},
        "counted": {name: (1, 2, 1) for name in graphppis.SETS},
        "settings": {"device": "cpu"},
    }


def every_metric(value, threshold=0.2):
    row = {key: value for _, key in graphppis.METRICS}
    row["threshold"] = threshold
    return row


# --- the published figures the comparison is made against -------------------

def test_every_published_figure_is_also_in_the_document_that_recorded_it():
    """A figure in the driver that the reading did not record is a typo."""
    numbers = set(re.findall(r"\d\.\d{3}", TARGETS))
    for key, (value, _) in graphppis.PUBLISHED.items():
        assert f"{value:.3f}" in numbers, key


def test_every_published_figure_names_the_table_it_was_read_from():
    for key, (_, source) in graphppis.PUBLISHED.items():
        assert source.strip(), key
        assert "table" in source.lower(), key


def test_the_model_we_use_has_exactly_the_two_figures_the_article_prints():
    ours = {(s, m) for (model, s, m) in graphppis.PUBLISHED if model == "fast"}
    assert ours == {("Test_60", "AUROC"), ("Test_60", "AUPRC")}


def test_no_published_figure_is_claimed_for_a_set_the_article_leaves_blank():
    for model, set_name, _ in graphppis.PUBLISHED:
        if model == "fast":
            assert set_name == "Test_60"


def test_the_published_figures_appear_in_the_committed_report():
    for (_, _, _), (value, _) in graphppis.PUBLISHED.items():
        assert f"{value:.3f}" in REPRODUCTION


def test_the_dataset_counts_checked_before_running_match_the_report():
    for name, (positive, total) in graphppis.PUBLISHED_SETS.items():
        assert f"{positive} of {total}" in REPRODUCTION, name


# --- the tolerance ----------------------------------------------------------

def test_the_bands_are_the_ones_the_design_fixed():
    assert "±0.01 of the published figure for a ranking measure" in FLAT
    assert "±0.02" in DESIGN
    assert graphppis.BANDS["AUROC"] == 0.01
    for metric in ("AUPRC", "MCC", "F1", "Precision", "Recall"):
        assert graphppis.BANDS[metric] == 0.02


def test_every_metric_compared_has_a_band():
    for _, _, metric in graphppis.PUBLISHED:
        assert metric in graphppis.BANDS


def test_the_featurisation_band_is_the_ranking_band_and_not_a_new_one():
    assert featurisation.BAND == graphppis.BANDS["AUROC"]
    assert featurisation.PUBLISHED_AUROC == \
        graphppis.PUBLISHED[("fast", "Test_60", "AUROC")][0]


def test_a_difference_inside_the_band_passes_and_one_outside_misses():
    assert graphppis.verdict(0.500, 0.509, 0.01)[1] == "pass"
    assert graphppis.verdict(0.500, 0.491, 0.01)[1] == "pass"
    assert graphppis.verdict(0.500, 0.512, 0.01)[1] == "MISS"
    assert graphppis.verdict(0.500, 0.488, 0.01)[1] == "MISS"


def test_the_band_is_inclusive_where_the_arithmetic_is_exact():
    """A difference equal to the band passes.

    Checked with values a binary float holds exactly. Written that way on
    purpose: at a band of a hundredth, a difference that is arithmetically
    equal to it can land a few parts in a thousand of a billionth above it and
    be refused. Nothing measured here is near the edge - the widest difference
    is well inside - so the behaviour at the edge is pinned down rather than
    relied on.
    """
    assert graphppis.verdict(0.0, 0.5, 0.5)[1] == "pass"
    assert graphppis.verdict(0.0, 0.25, 0.25)[1] == "pass"


# --- a miss must be reported as a miss --------------------------------------

def test_a_fabricated_miss_is_reported_as_a_miss(tmp_path):
    rows = {(model, name): every_metric(0.0)
            for model, _, _, _, _ in graphppis.VARIANTS
            for name in graphppis.SETS}
    out = tmp_path / "r.txt"
    _, misses = graphppis.report(found_for(rows), out)
    text = out.read_text()
    assert len(misses) == len(graphppis.PUBLISHED)
    assert "MISSES the tolerance" in text
    assert "PASSES" not in text
    assert "the method is not used" in text


def test_a_miss_names_every_metric_that_missed(tmp_path):
    rows = {(model, name): every_metric(0.0)
            for model, _, _, _, _ in graphppis.VARIANTS
            for name in graphppis.SETS}
    out = tmp_path / "r.txt"
    graphppis.report(found_for(rows), out)
    text = out.read_text()
    named = {v[0]: v[1] for v in graphppis.VARIANTS}
    for model, set_name, metric in graphppis.PUBLISHED:
        assert f"{named[model]} {set_name} {metric}:" in text


def test_a_result_that_lands_on_every_figure_is_reported_as_a_pass(tmp_path):
    rows = {}
    for model, _, _, _, _ in graphppis.VARIANTS:
        for name in graphppis.SETS:
            row = every_metric(0.5)
            for key_model, key_set, metric in graphppis.PUBLISHED:
                if key_model == model and key_set == name:
                    their_key = dict(graphppis.METRICS)[metric]
                    row[their_key] = graphppis.PUBLISHED[
                        (key_model, key_set, metric)][0]
            rows[(model, name)] = row
    out = tmp_path / "r.txt"
    _, misses = graphppis.report(found_for(rows), out)
    assert misses == []
    text = out.read_text()
    assert "PASSES" in text
    assert "MISSES the tolerance" not in text


def test_one_metric_outside_the_band_is_enough_to_fail(tmp_path):
    rows = {}
    for model, _, _, _, _ in graphppis.VARIANTS:
        for name in graphppis.SETS:
            row = every_metric(0.5)
            for key_model, key_set, metric in graphppis.PUBLISHED:
                if key_model == model and key_set == name:
                    their_key = dict(graphppis.METRICS)[metric]
                    row[their_key] = graphppis.PUBLISHED[
                        (key_model, key_set, metric)][0]
            rows[(model, name)] = row
    rows[("fast", "Test_60")]["AUC"] = 0.9
    out = tmp_path / "r.txt"
    _, misses = graphppis.report(found_for(rows), out)
    assert [(m[0], m[1], m[2]) for m in misses] == \
        [("GraphPPIS*", "Test_60", "AUROC")]
    text = out.read_text()
    assert "MISSES the tolerance" in text
    assert "PASSES" not in text


def test_a_set_with_no_published_figure_gets_no_verdict(tmp_path):
    rows = {(model, name): every_metric(0.5)
            for model, _, _, _, _ in graphppis.VARIANTS
            for name in graphppis.SETS}
    out = tmp_path / "r.txt"
    graphppis.report(found_for(rows), out)
    for line in out.read_text().splitlines():
        if line.startswith("GraphPPIS*") and "Test_315" in line:
            assert "pass" not in line and "MISS" not in line


# --- the two models are kept apart ------------------------------------------

def test_the_two_variants_differ_in_width_embedding_and_weights():
    by_label = {v[0]: v for v in graphppis.VARIANTS}
    assert by_label["fast"][2] == "b" and by_label["fast"][3] == 34
    assert by_label["full"][2] == "e" and by_label["full"][3] == 54
    assert "fast" in by_label["fast"][4] and "slow" in by_label["full"][4]


def test_the_featurisation_driver_runs_only_the_model_we_use():
    assert featurisation.WIDTH == 34
    assert "fast" in featurisation.WEIGHTS


def test_the_report_says_which_model_this_work_uses():
    assert "THIS IS THE MODEL THIS WORK USES" in REPRODUCTION
    assert "NOT used on our antigens" in REPRODUCTION


# --- the featurisation driver -----------------------------------------------

def test_a_chain_identifier_is_written_only_into_its_own_column(tmp_path):
    line = ("ATOM      1  N   ASP     1      11.860  13.207  12.724  "
            "1.00 21.64           N")
    src, dst = tmp_path / "a.pdb", tmp_path / "b.pdb"
    src.write_text(line + "\n")
    featurisation.chain_file(src, dst)
    got = dst.read_text().splitlines()[0]
    assert got[21] == "A"
    assert got[:21] == line[:21]
    assert got[22:] == line[22:]


def test_a_line_that_is_not_an_atom_is_left_alone(tmp_path):
    src, dst = tmp_path / "a.pdb", tmp_path / "b.pdb"
    src.write_text("HEADER    SOMETHING\nTER\n")
    featurisation.chain_file(src, dst)
    assert dst.read_text().splitlines()[0] == "HEADER    SOMETHING"


def test_the_channel_groups_cover_every_column_exactly_once():
    seen = []
    for _, columns in featurisation.CHANNELS:
        seen += list(columns)
    assert sorted(seen) == list(range(14))


def test_a_difference_is_attributed_to_the_column_group_it_sits_in():
    numpy = pytest.importorskip("numpy")
    a = numpy.zeros((3, 14))
    b = numpy.zeros((3, 14))
    b[0, 4] = 0.5
    assert featurisation.channel_of(a, b, numpy) == "exposed area"
    b[0, 7] = 1.0
    assert "secondary structure" in featurisation.channel_of(a, b, numpy)
    assert "backbone angles" not in featurisation.channel_of(a, b, numpy)


def test_an_empty_row_does_not_make_the_normalisation_infinite():
    numpy = pytest.importorskip("numpy")
    matrix = numpy.zeros((3, 3), dtype="float32")
    matrix[0, 0] = 1.0
    with numpy.errstate(divide="ignore"):
        got = featurisation.normalise(matrix, numpy)
    assert numpy.isfinite(got).all()


def test_the_precision_cutoff_cannot_change_a_verdict(tmp_path):
    """It describes the features; only the ranking band decides."""
    base = {"rows": [("1abcA", 10, 9.0, 1.0, 9.0, 5, "everything")],
            "refused": [], "unpaired": [], "missing": [],
            "theirs": 0.5, "entries": 1,
            "versions": {"secondary structure": "x", "distance program": "y"}}
    inside = dict(base, ours=featurisation.PUBLISHED_AUROC)
    outside = dict(base, ours=featurisation.PUBLISHED_AUROC + 0.5)
    assert featurisation.report(inside, tmp_path / "a.txt") is True
    assert featurisation.report(outside, tmp_path / "b.txt") is False


def test_a_failed_featurisation_check_refuses_to_license_an_absolute_figure(
        tmp_path):
    found = {"rows": [], "refused": [], "unpaired": [], "missing": [],
             "ours": 0.1, "theirs": 0.5, "entries": 0,
             "versions": {"secondary structure": "x", "distance program": "y"}}
    out = tmp_path / "r.txt"
    assert featurisation.report(found, out) is False
    text = out.read_text()
    assert "may\nnot be set beside the published one" in text \
        or "may not be set beside" in text.replace("\n", " ")
    assert "The band is not widened" in text


def test_the_committed_featurisation_report_states_the_gap_it_leaves():
    assert "THE GAP THIS LEAVES" in FEATURISATION
    assert "NOT exercised here" in FEATURISATION
    assert "network policy refuses" in FEATURISATION


def test_a_chain_not_carried_through_is_listed_and_not_dropped(tmp_path):
    found = {"rows": [], "refused": [("2xyzB", "RuntimeError: refused")],
             "unpaired": [("3xyzC", 10, 11, False)], "missing": ["4xyzD"],
             "ours": featurisation.PUBLISHED_AUROC, "theirs": 0.5,
             "entries": 4,
             "versions": {"secondary structure": "x", "distance program": "y"}}
    out = tmp_path / "r.txt"
    featurisation.report(found, out)
    text = out.read_text()
    for entry in ("2xyzB", "3xyzC", "4xyzD"):
        assert entry in text
    assert "not over the same set as the published figure" in text


# --- the overlap counter ----------------------------------------------------

def test_an_identifier_splits_into_an_entry_and_a_chain():
    assert overlap.split("1ay7A") == ("1ay7", "A")
    assert overlap.split("3WDGB") == ("3wdg", "B")


def test_a_chain_match_and_an_entry_match_are_counted_apart():
    got = overlap.compare({("1ay7", "A"), ("9zzz", "Q")}, ["1ay7A", "1b6cB"])
    assert got["chains"] == [("1ay7", "A")]
    assert got["entries"] == ["1ay7"]
    assert got["other_chain"] == []


def test_the_same_crystal_on_another_chain_is_neither_counted_as_a_chain_hit():
    got = overlap.compare({("1ay7", "A")}, ["1ay7B"])
    assert got["chains"] == []
    assert got["entries"] == ["1ay7"]
    assert got["other_chain"] == ["1ay7"]


def test_the_partner_chain_of_a_held_out_chain_is_found():
    got = overlap.partners(["1ay7A", "9zzzZ"], ["1ay7B", "1ay7C"])
    assert got == [("1ay7A", ["1ay7B", "1ay7C"])]


def test_a_chain_in_both_sets_is_not_reported_as_a_partner():
    assert overlap.partners(["1ay7A"], ["1ay7A"]) == []


def test_multi_letter_chain_fields_are_expanded_to_single_chains(tmp_path):
    table = tmp_path / "c.tsv"
    table.write_text("case\tarm\tbound_pdb\tbound_chains\tunbound_pdb\t"
                     "unbound_chains\n"
                     "X\tmain\t1AHW\tAB\t1FGN\tLH\n")
    cases, bound, unbound = overlap.benchmark(table, "main")
    assert cases == {"X"}
    assert bound == {("1ahw", "A"), ("1ahw", "B")}
    assert unbound == {("1fgn", "L"), ("1fgn", "H")}


def test_only_the_named_arm_is_counted(tmp_path):
    table = tmp_path / "c.tsv"
    table.write_text("case\tarm\tbound_pdb\tbound_chains\tunbound_pdb\t"
                     "unbound_chains\n"
                     "X\tmain\t1AHW\tA\t1FGN\tL\n"
                     "Y\tantibody\t2ZZZ\tB\t3ZZZ\tM\n")
    cases, bound, _ = overlap.benchmark(table, "main")
    assert cases == {"X"} and bound == {("1ahw", "A")}


def test_the_overlap_is_countable_without_reading_a_measured_column(tmp_path):
    """Nonsense in the result columns must not stop the count."""
    table = tmp_path / "a.tsv"
    table.write_text(
        "subset\taccession\tpdb\tchain\tref_pdb\tref_chain\tauc_bound\t"
        "auc_free\n"
        "keep\tP1\t1abc\tA\t2def\tB\tnot a number\t\n"
        "drop\tP2\t3ghi\tC\t4jkl\tD\t!!!\t???\n")
    antigen, reference = overlap.our_antigens(table, "keep")
    assert antigen == {("1abc", "A")}
    assert reference == {("2def", "B")}


def test_a_blank_reference_is_not_counted_as_a_structure(tmp_path):
    table = tmp_path / "a.tsv"
    table.write_text("subset\taccession\tpdb\tchain\tref_pdb\tref_chain\n"
                     "keep\tP1\t1abc\tA\t\t\n")
    antigen, reference = overlap.our_antigens(table, "keep")
    assert antigen == {("1abc", "A")} and reference == set()


def test_the_committed_overlap_report_says_its_counts_are_a_floor():
    assert "A FLOOR, NOT AN" in OVERLAP
    assert "No sequence-identity" in OVERLAP
    assert "homolog" in OVERLAP.lower() or "relative" in OVERLAP.lower()


def test_the_committed_overlap_report_states_the_one_sided_asymmetry():
    assert "THIS MATTERS AND IS NOT A DETAIL" in OVERLAP
    assert "bound structures sharing an entry" in OVERLAP


def test_an_overlap_on_one_side_only_is_called_out(tmp_path):
    found = {
        "overlap": {"antigen": {"chains": [], "entries": [], "other_chain": []},
                    "reference": {"chains": [], "entries": [],
                                  "other_chain": []},
                    "bound": {"chains": [("1abc", "A")], "entries": ["1abc"],
                              "other_chain": []},
                    "unbound": {"chains": [], "entries": [],
                                "other_chain": []}},
        "order": [("our antigens", "antigen"),
                  ("the references we compare against", "reference"),
                  ("benchmark main arm, bound", "bound"),
                  ("benchmark main arm, unbound", "unbound")],
        "partners": [], "fitted_chains": 1, "fitted_entries": 1, "cases": 1,
        "antigen_chains": 0, "antigen_entries": 0, "reference_chains": 0,
        "reference_entries": 0, "bound_chains": 1, "unbound_chains": 0,
    }
    out = tmp_path / "o.txt"
    overlap.report(found, out)
    text = out.read_text()
    assert "THIS MATTERS AND IS NOT A DETAIL" in text
    assert "cannot" in text


def test_no_overlap_at_all_is_not_reported_as_a_clean_bill(tmp_path):
    empty = {"chains": [], "entries": [], "other_chain": []}
    found = {
        "overlap": {k: dict(empty) for k in
                    ("antigen", "reference", "bound", "unbound")},
        "order": [("our antigens", "antigen"),
                  ("the references we compare against", "reference"),
                  ("benchmark main arm, bound", "bound"),
                  ("benchmark main arm, unbound", "unbound")],
        "partners": [], "fitted_chains": 1, "fitted_entries": 1, "cases": 1,
        "antigen_chains": 0, "antigen_entries": 0, "reference_chains": 0,
        "reference_entries": 0, "bound_chains": 0, "unbound_chains": 0,
    }
    out = tmp_path / "o.txt"
    overlap.report(found, out)
    text = out.read_text()
    assert "weaker statement than it sounds" in text
    assert "does not retire it" in text


# --- the design the drivers answer to ---------------------------------------

def test_the_design_addition_is_marked_as_an_addition():
    assert "## Addition: what the gate before the measurement established" \
        in DESIGN
    assert "**This section is an addition.** Nothing above it is altered." \
        in DESIGN


def test_the_design_forbids_a_threshold_figure_on_our_antigens():
    assert "No threshold-dependent figure" in DESIGN
    assert "is not used either" in DESIGN


def test_the_design_records_the_published_gap_as_published():
    assert "known before our analysis" in DESIGN
    for value in ("0.328", "0.395", "0.280", "0.323"):
        assert value in DESIGN


def test_the_design_keeps_the_second_comparison_out_of_the_family():
    assert "it does not enter the Holm correction" in DESIGN
