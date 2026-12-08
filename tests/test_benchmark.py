# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Ranking statistics and label construction for the benchmark. All offline."""

from __future__ import annotations

import numpy as np
import pytest

from episieve import benchmark as bm


# --- ranking statistics ---------------------------------------------------

def test_perfect_and_inverted_rankings_bracket_the_scale():
    y = np.array([True] * 10 + [False] * 20)
    perfect = np.concatenate([np.ones(10), np.zeros(20)])
    assert bm.roc_auc(perfect, y) == pytest.approx(1.0)
    assert bm.roc_auc(-perfect, y) == pytest.approx(0.0)
    assert bm.average_precision(perfect, y) == pytest.approx(1.0)


def test_a_constant_score_is_exactly_uninformative():
    """Ties must average, not fall back on the order of the input."""
    y = np.array([True] * 10 + [False] * 20)
    assert bm.roc_auc(np.zeros(30), y) == pytest.approx(0.5)
    # Positives first and positives last are the same non-ranking.
    flipped = np.array([False] * 20 + [True] * 10)
    assert bm.average_precision(np.zeros(30), y) == pytest.approx(
        bm.average_precision(np.zeros(30), flipped), abs=0.05)


def test_average_precision_null_exceeds_the_positive_rate():
    """A random ranking beats prevalence, so prevalence is the wrong null."""
    y = np.array([True] * 30 + [False] * 70)
    assert bm.random_baseline_ap(y) > 0.30
    assert bm.random_baseline_ap(y) < 0.45


def test_ties_cannot_be_exploited_by_input_order():
    """A track that is constant among positives must not out-rank its AUC."""
    y = np.array([True] * 20 + [False] * 20)
    # Constant 1.0 on the first half, constant 0.0 on the second: separable.
    separable = np.concatenate([np.ones(20), np.zeros(20)])
    assert bm.roc_auc(separable, y) == pytest.approx(1.0)
    # The same values, but the labels are interleaved: no information.
    y2 = np.array([True, False] * 20)
    assert bm.roc_auc(separable, y2) == pytest.approx(0.5)
    assert bm.average_precision(separable, y2) == pytest.approx(
        bm.random_baseline_ap(y2), abs=0.05)


def test_stratification_removes_a_between_stratum_confound():
    """Two strata, each uninformative, but with different positive rates.

    Pooled, the score separates the classes perfectly, because it happens to
    be high wherever positives are common. Within strata it says nothing, and
    the stratified figure has to report that.
    """
    scores = np.concatenate([np.full(20, 10.0), np.full(20, 1.0)])
    labels = np.array([True] * 16 + [False] * 4 + [True] * 4 + [False] * 16)
    strata = np.array([0] * 20 + [1] * 20)
    assert bm.roc_auc(scores, labels) > 0.75
    pooled, used = bm.stratified_roc_auc(scores, labels, strata)
    assert used == 2
    assert pooled == pytest.approx(0.5)


def test_strata_with_one_class_are_skipped_not_counted():
    scores = np.array([1.0, 2.0, 3.0, 4.0])
    labels = np.array([True, False, True, True])
    strata = np.array([0, 0, 1, 1])
    _, used = bm.stratified_roc_auc(scores, labels, strata)
    assert used == 1


# --- label construction ---------------------------------------------------

REF = "MKTIIALSYIFCLVFAQKLPGNDNSTATLCLGHHAVPNGTLVKTITDDQIEVTNATELVQ"


def _pep(seq, positive):
    return bm.LabelledPeptide(seq, positive)


def test_peptides_are_located_and_deduplicated():
    peptides = [_pep(REF[10:25], True), _pep(REF[10:25], True),
                _pep(REF[30:45], False)]
    pset = bm.map_peptides(REF, peptides, "TEST")
    assert len(pset) == 2
    assert pset.n_positive == 1 and pset.n_negative == 1
    assert pset.starts.tolist() == [10, 30]


def test_a_peptide_absent_from_the_reference_is_counted_not_silently_dropped():
    pset = bm.map_peptides(REF, [_pep(REF[5:20], True),
                                 _pep("WWWWWWWWWW", True)], "TEST")
    assert len(pset) == 1
    assert pset.n_unmapped == 1


def test_a_sequence_with_both_outcomes_is_discarded():
    peptides = [_pep(REF[0:15], True), _pep(REF[0:15], False),
                _pep(REF[20:35], True)]
    pset = bm.map_peptides(REF, peptides, "TEST")
    assert len(pset) == 1
    assert pset.n_ambiguous == 1


def test_short_peptides_are_refused_as_positionally_meaningless():
    pset = bm.map_peptides(REF, [_pep(REF[0:15], True), _pep("CLG", True)],
                           "TEST", min_length=7)
    assert len(pset) == 1
    assert pset.n_short == 1


def test_no_locatable_peptide_raises_rather_than_scoring_nothing():
    with pytest.raises(bm.BenchmarkUnavailable):
        bm.map_peptides(REF, [_pep("WWWWWWWWWWWW", True)], "TEST")


def test_a_peptide_score_is_the_mean_over_its_span():
    pset = bm.map_peptides(REF, [_pep(REF[0:10], True)], "TEST", min_length=7)
    track = np.arange(len(REF), dtype=float)
    assert bm.score_peptides(track, pset)[0] == pytest.approx(4.5)


def test_nan_positions_are_ignored_inside_a_peptide():
    pset = bm.map_peptides(REF, [_pep(REF[0:10], True)], "TEST", min_length=7)
    track = np.full(len(REF), np.nan)
    track[3] = 2.0
    assert bm.score_peptides(track, pset)[0] == pytest.approx(2.0)


def test_a_positive_outcome_overrides_a_negative_one_at_residue_level():
    labels = bm.label_reference(REF, [_pep(REF[0:20], True),
                                      _pep(REF[10:30], False)], "TEST")
    assert labels.positive[:20].all()
    assert not labels.negative[:20].any()
    assert labels.negative[20:30].all()


def test_residues_with_no_assay_are_excluded_not_called_negative():
    labels = bm.label_reference(REF, [_pep(REF[0:20], True)], "TEST")
    assert labels.evaluable[:20].all()
    assert not labels.evaluable[20:].any()


# --- antibody footprints --------------------------------------------------

def _contact_row(tokens, positive=True, pdb="1abc", name="mAb"):
    return {"structure_descriptions": [", ".join(tokens)],
            "qualitative_measures": ["Positive" if positive else "Negative"],
            "pdb_ids": [pdb], "receptor_names": [name]}


def test_a_footprint_in_reference_numbering_is_accepted_unchanged():
    tokens = [f"{REF[i]}{i + 1}" for i in (5, 9, 14, 20, 24)]
    labels = bm.contact_labels(REF, [_contact_row(tokens)], "TEST")
    assert labels.n_shifted == 0 and labels.n_discarded == 0
    assert labels.positive[[5, 9, 14, 20, 24]].all()
    assert labels.negative[0]


def test_a_footprint_numbered_on_a_deletion_variant_is_renumbered():
    """A variant carrying a deletion numbers its residues three lower."""
    shift = 3
    tokens = [f"{REF[i]}{i + 1 - shift}" for i in (10, 15, 20, 25, 30, 35)]
    labels = bm.contact_labels(REF, [_contact_row(tokens)], "TEST")
    assert labels.n_shifted == 1 and labels.n_discarded == 0
    assert labels.positive[[10, 15, 20, 25, 30, 35]].all()


def test_a_footprint_that_no_single_shift_explains_is_discarded():
    tokens = ["W1", "W2", "W3", "W4", "W5", "W6", "W7", "W8"]
    with pytest.raises(bm.BenchmarkUnavailable):
        bm.contact_labels(REF, [_contact_row(tokens)], "TEST")


def test_negative_footprints_do_not_create_positives():
    tokens = [f"{REF[i]}{i + 1}" for i in (5, 9, 14, 20)]
    labels = bm.contact_labels(REF, [_contact_row(tokens, positive=False)], "TEST")
    assert not labels.positive.any()
    # Touched by a negative outcome, so not available as a negative either.
    assert not labels.negative[[5, 9, 14, 20]].any()


def test_contact_counts_accumulate_over_antibodies():
    tokens = [f"{REF[i]}{i + 1}" for i in (5, 9, 14)]
    rows = [_contact_row(tokens, name="a", pdb="1abc"),
            _contact_row(tokens, name="b", pdb="2abc")]
    labels = bm.contact_labels(REF, rows, "TEST")
    assert labels.contact_count[5] == 2
    assert labels.n_antibodies == 2 and labels.n_structures == 2


def test_point_annotations_without_a_cited_structure_are_skipped():
    """A record citing no structure is an escape position, not a footprint."""
    footprint = _contact_row([f"{REF[i]}{i + 1}" for i in (5, 9, 14, 20, 24)])
    point = _contact_row([f"{REF[30]}31"], pdb=None)
    point["pdb_ids"] = []
    labels = bm.contact_labels(REF, [footprint, point], "TEST")
    assert labels.n_epitopes == 1
    assert labels.n_without_structure == 1
    assert not labels.positive[30]
    # Skipped entirely, so the position stays available as a negative.
    assert labels.negative[30]


def test_point_annotations_can_be_pooled_back_in_on_request():
    footprint = _contact_row([f"{REF[i]}{i + 1}" for i in (5, 9, 14, 20, 24)])
    point = _contact_row([f"{REF[30]}31"])
    point["pdb_ids"] = []
    labels = bm.contact_labels(REF, [footprint, point], "TEST", require_pdb=False)
    assert labels.n_epitopes == 2
    assert labels.n_without_structure == 0
    assert labels.positive[30]


def test_the_median_footprint_size_is_reported():
    rows = [_contact_row([f"{REF[i]}{i + 1}" for i in range(0, 8)]),
            _contact_row([f"{REF[i]}{i + 1}" for i in range(10, 30)])]
    labels = bm.contact_labels(REF, rows, "TEST")
    assert labels.median_footprint == pytest.approx(14.0)


def test_the_offset_search_prefers_no_shift_when_it_fits():
    """A tie must not place a record at a distant position that happens to match."""
    # A single leucine at position 31; the reference carries leucine at several
    # other positions, so many offsets explain it equally well.
    row = _contact_row([f"{REF[30]}31"])
    labels = bm.contact_labels(REF, [row], "TEST")
    assert labels.n_shifted == 0
    assert labels.positive[30]
