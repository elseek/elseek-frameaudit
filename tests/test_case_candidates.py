# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The candidate measurement for the three-frame display case.

What is pinned down here is the discipline of a selection aid, not which
case anyone is shown. The superposition has to agree with an
implementation this work did not write and has to be blind to a rigid
motion of either set. The interface rule has to be the benchmark's own,
on the partner alone, and the sentence that sets it has to still stand in
the file it is quoted from, as does the sentence that sets the confidence
bands. Every antigen the three-frame table scores has to be either
measured or listed with the reason it was not. Each figure beside a
candidate has to be the committed figure of that antigen rather than a
recomputation. And the ordering has to be reported as a presentation
choice, with no benchmark class assigned to any case.

No figure is written down here. Each is read from a committed table and
checked against another committed file or against the code.
"""
import csv
import importlib.util
import sys
from decimal import Decimal
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

FEAT = ROOT / "analysis" / "feat"

#: The pairing itself is read back from the file the three-frame run leaves
#: behind. That file is coordinates and is not committed, so on a checkout
#: that has not been run the test says what is missing rather than failing.
THREE_FRAMES = ROOT / "work" / "feat" / "three_frames.jsonl"
WAS_RUN = pytest.mark.skipif(
    not THREE_FRAMES.exists(),
    reason="work/feat/three_frames.jsonl is written by the run, not committed")


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cand = load("feat_case_candidates", "analysis/feat/case_candidates.py")
REPORT = (FEAT / "case_candidates.txt").read_text()


def flat(text):
    return " ".join(str(text).split())


FLAT = flat(REPORT)


def table():
    with open(FEAT / "case_candidates.tsv", newline="",
              encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


TABLE = table()


def committed_gains():
    out = {}
    with open(FEAT / "predicted_frame.tsv", newline="",
              encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["feature"] != cand.FEATURE:
                continue
            out.setdefault(row["antigen"], {})[row["comparison"]] = row
    return out


def same(stored, printed, places):
    """Whether a printed figure is the stored one at that many places.

    Compared in decimal and not in binary, because the stored figure is
    text and a half-unit test on floats fails on a figure that sits
    exactly on the half.
    """
    unit = Decimal(1).scaleb(-places) / 2
    return abs(Decimal(str(stored)) - Decimal(str(printed))) <= unit


# --- the published sentences the measurement stands on -----------------------

def test_every_published_sentence_is_still_in_the_file_it_is_quoted_from():
    held = cand.quotations()
    assert set(held) == {cand.DEFINITION, cand.DESIGN, cand.FLOOR}


def test_an_edited_away_quotation_stops_the_run():
    with pytest.raises(SystemExit):
        cand.quotations(((cand.DEFINITION, ("a line no file carries",)),))


def test_the_interface_radius_is_the_one_the_quoted_sentence_sets():
    text = cand.DEFINITION.read_text()
    assert cand.RADIUS == 10.0
    assert "within 10 A of any atom of the" in flat(text)


def test_the_confidence_floor_is_the_module_s_own_and_not_a_new_value():
    from episieve import predicted
    assert predicted.MIN_GLOBAL_PLDDT == 70.0
    assert "MIN_GLOBAL_PLDDT" in FLAT


# --- the superposition -------------------------------------------------------

def points(n, seed):
    return np.asarray(
        np.random.default_rng(seed).normal(size=(n, 3)), dtype=float)


def test_the_superposition_agrees_with_an_implementation_not_written_here():
    """Biopython's own superimposer, on the same two sets."""
    from Bio.PDB.Atom import Atom
    from Bio.PDB.Superimposer import Superimposer

    first, second = points(24, 11), points(24, 12)

    def atoms(coords):
        return [Atom("CA", c, 0.0, 1.0, " ", "CA", i, "C")
                for i, c in enumerate(coords)]

    sup = Superimposer()
    sup.set_atoms(atoms(first), atoms(second))
    assert cand.superposed_rmsd(first, second) == pytest.approx(
        float(sup.rms), abs=1e-6)


def test_a_rigid_motion_of_one_set_changes_no_displacement():
    first, second = points(18, 21), points(18, 22)
    turn, _ = np.linalg.qr(points(3, 23))
    if np.linalg.det(turn) < 0:
        turn[:, 0] *= -1
    moved = second @ turn + np.asarray([7.0, -3.0, 11.0])
    assert cand.superposed_rmsd(first, moved) == pytest.approx(
        cand.superposed_rmsd(first, second), abs=1e-9)


def test_identical_coordinates_displace_by_nothing():
    first = points(12, 31)
    assert cand.superposed_rmsd(first, first.copy()) == pytest.approx(
        0.0, abs=1e-9)


# --- the two concentration measures ------------------------------------------

def test_the_radius_of_gyration_is_the_root_mean_square_distance():
    square = np.asarray([[1.0, 0, 0], [-1.0, 0, 0], [0, 1.0, 0],
                         [0, -1.0, 0]])
    assert cand.gyration(square) == pytest.approx(1.0)
    assert cand.gyration(square + 5.0) == pytest.approx(1.0)


def test_the_runs_are_the_stretches_of_consecutive_positions():
    assert cand.runs([]) == 0
    assert cand.runs([4]) == 1
    assert cand.runs([4, 5, 6]) == 1
    assert cand.runs([4, 6, 7, 20]) == 3
    assert cand.runs([20, 4, 7, 6]) == 3


# --- the interface rule ------------------------------------------------------

def test_the_interface_rule_reads_the_partner_and_not_the_subject():
    at = {1: {"ca": np.zeros(3), "atoms": np.asarray([[0.0, 0, 0]])},
          2: {"ca": np.zeros(3), "atoms": np.asarray([[50.0, 0, 0]])}}
    partner = np.asarray([[9.0, 0, 0]])
    assert cand.interface(at, partner, radius=10.0) == {1}
    assert cand.interface(at, np.zeros((0, 3))) == set()


# --- what the record accounts for --------------------------------------------

def test_every_antigen_the_three_frame_table_scores_is_accounted_for():
    scored = set(committed_gains())
    listed = {row["accession"] for row in TABLE}
    section = FLAT.split("What had no measurement, and why")[1]
    left = {a for a in scored - listed if a in section}
    assert listed | left == scored
    assert len(listed) + len(left) == len(scored)


def test_each_antigen_with_no_measurement_is_listed_with_a_reason():
    scored = set(committed_gains())
    listed = {row["accession"] for row in TABLE}
    section = REPORT.split("What had no measurement, and why")[1]
    for accession in sorted(scored - listed):
        line = [ln for ln in section.splitlines() if accession in ln]
        assert line, accession
        assert len(line[0].split(accession)[1].strip()) > 10


# --- the figures beside each candidate ---------------------------------------

def test_each_increment_is_the_committed_increment_of_that_antigen():
    held = committed_gains()
    for row in TABLE:
        rows = held[row["accession"]]
        three = rows["all three frames side by side"]
        against = rows["predicted against bound"]
        assert float(row["gain_bound"]) == float(three["gain_first"])
        assert float(row["gain_free"]) == float(three["gain_second"])
        assert float(row["gain_predicted"]) == float(against["gain_first"])


def test_each_mean_confidence_is_the_committed_one():
    held = cand.confidence()
    for row in TABLE:
        assert float(row["mean_plddt"]) == held[row["accession"]]


@WAS_RUN
def test_each_pairing_is_the_committed_pairing():
    held = cand.paired()
    for row in TABLE:
        rec = held[row["accession"]]
        assert (row["pdb"], row["chain"]) == (rec["pdb"], rec["chain"])
        assert (row["ref_pdb"], row["ref_chain"]) == (
            rec["ref_pdb"], rec["ref_chain"])
        assert row["entry_id"] == rec["entry_id"]


# --- the ordering ------------------------------------------------------------

def test_the_best_of_each_property_takes_the_first_rank():
    best = {"rank_displacement": ("i_rmsd", min),
            "rank_confidence": ("mean_plddt", max),
            "rank_size": ("chain_residues", min),
            "rank_concentration": ("rg_ratio", min)}
    for rank, (column, way) in best.items():
        edge = way(float(row[column]) for row in TABLE)
        first = [row for row in TABLE if int(row[rank]) == 1]
        assert first
        for row in first:
            assert float(row[column]) == edge


def test_two_candidates_alike_in_a_property_share_its_rank():
    for rank, column in (("rank_displacement", "i_rmsd"),
                         ("rank_size", "chain_residues")):
        seen = {}
        for row in TABLE:
            seen.setdefault(float(row[column]), set()).add(int(row[rank]))
        for value, ranks in seen.items():
            assert len(ranks) == 1, (column, value)


def test_the_rank_sum_is_the_sum_of_the_four_ranks():
    for row in TABLE:
        assert int(row["rank_sum"]) == sum(
            int(row[k]) for k in ("rank_displacement", "rank_confidence",
                                  "rank_size", "rank_concentration"))


def test_the_table_is_written_in_the_order_the_sum_puts_it_in():
    sums = [int(row["rank_sum"]) for row in TABLE]
    assert sums == sorted(sums)


# --- the report against its table --------------------------------------------

def shown():
    """The accessions the report prints, in the order it prints them."""
    section = REPORT.split("The ten, as the ranking puts them")[1]
    section = section.split("The increment is")[0]
    out = []
    for line in section.splitlines():
        head = line.split()
        if line.startswith("   ") and head and head[0] in {
                row["accession"] for row in TABLE}:
            out.append(head)
    return out


def test_the_report_prints_the_rows_the_ranking_puts_first():
    rows = shown()
    assert len(rows) == 2 * cand.SHOW
    for i, head in enumerate(rows):
        assert head[0] == TABLE[i % cand.SHOW]["accession"]


def test_every_figure_the_report_prints_is_a_figure_of_its_table():
    rows = shown()
    first, second = rows[:cand.SHOW], rows[cand.SHOW:]
    for head, row in zip(first, TABLE):
        for got, column in zip(head[1:], ("pdb", "chain", "ref_pdb",
                                          "ref_chain", "ref_state",
                                          "entry_id", "chain_residues",
                                          "scored", "labelled",
                                          "interface_10a")):
            assert got == row[column], (row["accession"], column)
    places = {"i_rmsd": 3, "ca_pairs": 0, "mean_plddt": 2, "rg_ratio": 3,
              "segments": 0, "gain_bound": 4, "gain_free": 4,
              "gain_predicted": 4, "rank_sum": 0}
    for head, row in zip(second, TABLE):
        for got, column in zip(head[1:], places):
            assert same(row[column], got, places[column]), (
                row["accession"], column, row[column], got)


def test_the_bands_count_every_candidate_once_and_no_more():
    rows = [{"i_rmsd": float(r["i_rmsd"]),
             "mean_plddt": float(r["mean_plddt"])} for r in TABLE]
    displacement, confidence = cand.bands(rows)
    assert sum(n for _, n in displacement) == len(TABLE)
    assert sum(n for _, n in confidence) == len(TABLE)
    for name, count in displacement + confidence:
        assert f"{name}" in FLAT
        assert f"{count}" in FLAT


def test_the_confidence_bands_are_inclusive_where_the_quotation_is():
    """A mean of exactly 90 is in the very high band, as the quotation
    writes the boundary."""
    rows = [{"i_rmsd": 1.0, "mean_plddt": 90.0}]
    displacement, confidence = cand.bands(rows)
    assert dict(confidence)["very high, pLDDT >= 90"] == 1
    assert dict(confidence)["confident, 90 > pLDDT >= 70"] == 0


# --- what the record says about itself ---------------------------------------

def test_the_ordering_is_reported_as_a_presentation_choice():
    assert "presentation choice" in FLAT
    assert "It chooses nothing" in FLAT


def test_no_benchmark_class_is_assigned_to_any_candidate():
    assert "no class is assigned" in FLAT
    for word in ("rigid-body", "medium", "difficult"):
        assert word in FLAT
    assert "no case here is called" in FLAT


def test_the_empty_confidence_band_is_marked_as_a_construction():
    assert "empty by construction and not by" in FLAT
    assert f"there are {cand.below_the_floor()} of them" in FLAT


def test_one_antigen_s_increment_is_not_offered_as_an_estimate():
    assert "is not an estimate of its own" in FLAT


def test_no_cut_is_applied_to_any_of_the_four_properties():
    assert "No cut is applied" in FLAT
    assert "ratios and counts, not cuts" in FLAT
