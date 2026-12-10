# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The three stages that score a published predictor on both coordinate states.

The measurement is a difference of two areas under a curve, and almost
everything that could quietly ruin it is an alignment: a score put on the
wrong residue, a residue the method silently dropped, a position frame
confused with another. So most of what is pinned down here is alignment, on
inputs small enough to check by eye.

The rest guards the two things the design is most insistent about. The arms
must be the subset the committed feature tables are on, so the case set is
read out of a committed table and tested against it. And the overlap on the
benchmark arm is one-sided, so the counting of it must not depend on the
benchmark's own receptor-and-ligand labelling, which is sometimes the other
way round to the files it distributes.
"""
import importlib.util
import re
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


inputs = load("gp_inputs", "analysis/rescore/graphppis_inputs.py")
bf = load("gp_boundfree", "analysis/rescore/graphppis_boundfree.py")

REPORT = (ROOT / "analysis" / "rescore" / "graphppis_boundfree.txt").read_text()
FLAT = re.sub(r"\s+", " ", REPORT)
PER_ANTIGEN = (ROOT / "analysis" / "feat"
               / "graphppis_per_antigen.tsv").read_text()
PER_SIDE = (ROOT / "analysis" / "rescore"
            / "graphppis_per_side.tsv").read_text()


def atom(name, resname, number, code=" ", element="C", x=1.0):
    return (f"ATOM      1  {name:<3s} {resname:>3s} A{number:>4d}{code}"
            f"   {x:8.3f}{2.0:8.3f}{3.0:8.3f}{1.0:6.2f}{0.0:6.2f}"
            f"          {element:>2s}")


def chain(residues):
    """One chain's atom records: residues as (number, code, atom names)."""
    out = []
    for number, code, names in residues:
        for name in names:
            out.append(atom(name, "ALA", number, code))
    return "\n".join(out) + "\n"


# --- what the method is given -------------------------------------------------

def test_a_residue_is_one_run_of_a_number_and_an_insertion_code():
    text = chain([(7, " ", ("N", "CA")), (7, "A", ("N", "CA")),
                  (8, " ", ("N", "CA"))])
    assert [key for key, _ in inputs.residues_of(text)] == [
        (7, " "), (7, "A"), (8, " ")]


def test_the_inserted_residue_stays_a_residue_of_its_own():
    """The predictor's own rule would merge it; its distance program would not.

    That disagreement is what makes the method refuse such a chain, so the
    inserted residue has to survive renumbering as a row of its own.
    """
    text = chain([(7, " ", ("N", "CA")), (7, "A", ("N", "CA"))])
    _, order, touched = inputs.renumber(text)
    assert order == [(7, " "), (7, "A")]
    assert touched["inserted"] == 1


def test_renumbering_counts_from_one_and_blanks_the_insertion_code():
    text = chain([(31, " ", ("N", "CA")), (32, "B", ("N", "CA"))])
    out, _, _ = inputs.renumber(text)
    numbers = [line[22:27] for line in out.splitlines()
               if line.startswith("ATOM")]
    assert numbers == ["   1 ", "   1 ", "   2 ", "   2 "]


def test_renumbering_moves_no_coordinate_and_no_residue_name():
    text = chain([(5, " ", ("N", "CA", "C")), (6, " ", ("N", "CA", "C"))])
    out, _, _ = inputs.renumber(text)
    before = [line[:22] + line[27:] for line in text.splitlines()]
    after = [line[:22] + line[27:] for line in out.splitlines()
             if line.startswith("ATOM")]
    assert after == before


def test_a_residue_with_no_alpha_carbon_is_dropped_and_counted():
    text = chain([(1, " ", ("N", "CA")), (2, " ", ("N", "C")),
                  (3, " ", ("N", "CA"))])
    _, order, touched = inputs.renumber(text)
    assert order == [(1, " "), (3, " ")]
    assert touched["no_alpha_carbon"] == 1


def test_a_chain_of_alpha_carbons_alone_is_marked_as_such():
    bare = chain([(1, " ", ("CA",)), (2, " ", ("CA",))])
    full = chain([(1, " ", ("N", "CA", "C", "O", "CB")),
                  (2, " ", ("N", "CA", "C", "O", "CB"))])
    assert inputs.renumber(bare)[2]["backbone_only"] is True
    assert inputs.renumber(full)[2]["backbone_only"] is False


def test_a_backbone_with_no_carbonyl_oxygen_is_marked_the_same_way():
    text = chain([(1, " ", ("N", "CA", "C")), (2, " ", ("N", "CA", "C"))])
    assert inputs.renumber(text)[2]["backbone_only"] is True


def test_the_chain_column_is_rewritten_and_the_rest_of_the_line_is_not():
    text = chain([(4, " ", ("N", "CA"))]).replace(" A   4", " Z   4")
    kept = inputs.chain_lines(text, "Z")
    assert len(kept) == 2
    assert all(line[21] == inputs.LETTER for line in kept)
    assert all(line[22:26] == "   4" for line in kept)


def test_only_the_asked_chain_survives():
    text = chain([(4, " ", ("N",))]) + chain([(4, " ", ("N",))]).replace(
        " A   4", " B   4")
    assert len(inputs.chain_lines(text, "A")) == 1


# --- alignment ---------------------------------------------------------------

def test_a_score_is_read_at_the_position_it_was_written_for():
    got = bf.at_positions([10, 11, 12], [0.1, 0.2, 0.3], [12, 10])
    assert list(got) == [0.3, 0.1]


def test_a_position_the_method_did_not_score_gets_nothing():
    got = bf.at_positions([10, 11], [0.1, 0.2], [10, 99])
    assert got[0] == 0.1
    assert np.isnan(got[1])


def test_a_residue_with_no_position_gets_nothing_on_either_side():
    got = bf.at_positions([10, None, 12], [0.1, 0.2, 0.3], [None, 12])
    assert np.isnan(got[0])
    assert got[1] == 0.3


def test_the_first_of_two_residues_sharing_a_position_is_the_one_read():
    got = bf.at_positions([10, 10], [0.4, 0.9], [10])
    assert got[0] == 0.4


# --- the minimums ------------------------------------------------------------

def features(values, epitope, surface):
    from episieve.featscore import AntigenFeatures

    return AntigenFeatures(antigen="x", pdb_id="x", chain="A",
                           values={bf.METHOD: np.asarray(values, float)},
                           epitope=np.asarray(epitope, bool),
                           surface=np.asarray(surface, bool))


def test_the_minimums_count_only_residues_the_column_values():
    n = 40
    values = [0.5] * n
    epitope = [True] * 5 + [False] * (n - 5)
    data = features(values, epitope, [True] * n)
    assert bf.enough(data, bf.METHOD, (5, 20)) is True
    blind = features([np.nan] * 5 + [0.5] * (n - 5), epitope, [True] * n)
    assert bf.enough(blind, bf.METHOD, (5, 20)) is False


def test_the_minimums_count_only_residues_inside_the_mask():
    n = 40
    data = features([0.5] * n, [True] * 5 + [False] * (n - 5),
                    [False] * 5 + [True] * (n - 5))
    assert bf.enough(data, bf.METHOD, (5, 20)) is False


# --- the estimate ------------------------------------------------------------

def test_the_difference_is_bound_minus_free_and_the_test_counts_directions():
    got = bf.paired({"bound": {"a": 0.6, "b": 0.7, "c": 0.8, "d": 0.4},
                     "free": {"a": 0.5, "b": 0.6, "c": 0.7, "d": 0.5}},
                    "antigen")
    assert got["units"] == 4
    assert got["pos"] == 3 and got["neg"] == 1
    assert got["difference"]["mean"] == pytest.approx(0.05)


def test_a_unit_present_on_only_one_side_enters_neither():
    got = bf.paired({"bound": {"a": 0.6, "b": 0.7},
                     "free": {"a": 0.5}}, "antigen")
    assert got["units"] == 1


def test_dropping_a_named_unit_leaves_the_others_where_they_were():
    rows = [{"accession": "a", "auc_bound": 0.9, "auc_free": 0.1},
            {"accession": "b", "auc_bound": 0.6, "auc_free": 0.5},
            {"accession": "c", "auc_bound": 0.7, "auc_free": 0.6}]
    whole = bf.antigen_summary(rows)
    without = bf.antigen_summary(rows, ["a"])
    assert whole["units"] == 3 and without["units"] == 2
    assert without["difference"]["mean"] == pytest.approx(0.1)


# --- the overlap, and the labelling it must not depend on --------------------

def lookup_entry(case, which, bound_pdb, bound_chains, unbound_pdb, chains):
    return {"case": case, "side": which, "arm": "main",
            "difficulty": "Rigid-body", "scop_redundant": False,
            "generated": False, "stratum": "apo", "bound_pdb": bound_pdb,
            "bound_chains": bound_chains, "unbound_pdb": unbound_pdb,
            "chains": [{"bound_chain": b, "free_chain": f} for b, f in chains]}


def test_an_overlap_on_the_bound_side_is_counted_and_one_on_the_free_side_apart():
    lookup = {("C1", "receptor"): lookup_entry(
        "C1", "receptor", "1ABC", "A", "2XYZ", [("A", "A")])}
    got = bf.benchmark_overlap(lookup, {("1abc", "A")})
    assert got["bound_cases"] == ["C1"] and got["unbound_cases"] == []
    got = bf.benchmark_overlap(lookup, {("2xyz", "A")})
    assert got["bound_cases"] == [] and got["unbound_cases"] == ["C1"]


def test_the_bound_overlap_is_counted_on_the_chains_that_were_scored():
    """Not on the benchmark table's chain letters, which can be the other side's."""
    lookup = {("C1", "receptor"): lookup_entry(
        "C1", "receptor", "1ABC", "Z", "2XYZ", [("A", "A")])}
    got = bf.benchmark_overlap(lookup, {("1abc", "A")})
    assert got["bound_chains"] == ["1abcA"]


def test_a_case_is_counted_once_however_many_of_its_chains_are_fitted_on():
    lookup = {("C1", "receptor"): lookup_entry(
        "C1", "receptor", "1ABC", "AB", "2XYZ", [("A", "A"), ("B", "B")])}
    got = bf.benchmark_overlap(lookup, {("1abc", "A"), ("1abc", "B")})
    assert got["bound_cases"] == ["C1"]
    assert len(got["bound_chains"]) == 2


def test_the_side_ordering_check_finds_an_opposite_case_and_not_an_agreeing_one(
        tmp_path):
    for name, text in (("1AAA_r_b.pdb", chain([(1, " ", ("N",))])),
                       ("1AAA_l_b.pdb",
                        chain([(1, " ", ("N",))]).replace(" A   1", " B   1")),
                       ("1BBB_r_b.pdb", chain([(1, " ", ("N",))])),
                       ("1BBB_l_b.pdb",
                        chain([(1, " ", ("N",))]).replace(" A   1", " B   1"))):
        (tmp_path / name).write_text(text)
    agrees = {
        ("1AAA_x", "receptor"): lookup_entry("1AAA_x", "receptor", "1AAA", "A",
                                             "2XYZ", [("A", "A")]),
        ("1AAA_x", "ligand"): lookup_entry("1AAA_x", "ligand", "1AAA", "B",
                                           "3XYZ", [("B", "B")])}
    opposite = {
        ("1BBB_x", "receptor"): lookup_entry("1BBB_x", "receptor", "1BBB", "B",
                                             "2XYZ", [("B", "B")]),
        ("1BBB_x", "ligand"): lookup_entry("1BBB_x", "ligand", "1BBB", "A",
                                           "3XYZ", [("A", "A")])}
    assert bf.swapped_sides(agrees, tmp_path) == []
    assert bf.swapped_sides(opposite, tmp_path) == ["1BBB_x"]


# --- what the design fixed before any score was read -------------------------

def test_all_three_subjects_have_a_direction_in_the_shared_table():
    from episieve.featscore import DIRECTION

    for name in ("scannet", "graphppis", "equippis"):
        assert DIRECTION[name] == +1


def test_the_case_set_is_the_one_the_committed_table_reports_the_feature_on():
    folds = load("gp_folds", "analysis/db5/fold_check.py")
    reported = folds.reported_cases(
        ROOT / "analysis" / "db5" / "db5_increments.tsv.gz")
    cases = reported[("bfactor_z", "bound_single")]
    assert f"cases the arm was put on {len(cases)}" in FLAT
    other = reported[("parker", "bound_single")]
    assert len(cases) < len(other)
    assert set(cases) < set(other)


def test_a_multi_line_refusal_is_put_on_one_line(tmp_path):
    path = tmp_path / "scores.jsonl"
    path.write_text('{"key": "k", "error": "first\\nsecond"}\n')
    _, refused = bf.scores_of(path)
    assert refused["k"] == "first second"


# --- the committed report ----------------------------------------------------

def test_the_report_says_neither_benchmark_row_is_the_primary():
    assert "NEITHER OF THOSE TWO ROWS IS THE PRIMARY" in REPORT


def test_the_report_states_the_direction_the_one_sided_overlap_pushes():
    assert "BIASED UPWARD BY CONSTRUCTION" in REPORT
    assert "pushed UP by the overlap" in FLAT


def test_the_report_puts_the_absolute_figure_beside_every_difference():
    for row in ("every antigen scored both ways", "the full set",
                "the fitted-on cases removed"):
        line = [ln for ln in REPORT.splitlines() if ln.strip().startswith(row)]
        assert len(line) == 1
        cells = line[0].split()
        assert sum(1 for c in cells if re.fullmatch(r"0\.\d{4}", c)) >= 2


def test_no_threshold_dependent_figure_is_reported():
    for column in ("f1", "precision", "recall", "accuracy", "mcc"):
        assert column not in PER_ANTIGEN.splitlines()[0].lower()
        assert column not in PER_SIDE.splitlines()[0].lower()
    assert "0.24" not in REPORT


def test_the_per_antigen_table_carries_one_row_for_every_unit_counted():
    rows = [r for r in PER_ANTIGEN.splitlines()[1:] if r.strip()]
    assert f"units scored on both sides {len(rows)}" in FLAT


def test_the_per_side_table_carries_both_states_of_the_benchmark():
    states = {line.split("\t")[2] for line in PER_SIDE.splitlines()[1:]
              if line.strip()}
    assert states == {"bound", "free"}


def test_the_report_names_the_family_the_p_value_was_corrected_over():
    assert "over a family of" in REPORT
    for name, _, _ in bf.FAMILY:
        assert name in REPORT
