# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The calibration's own arithmetic, checked where it is easy to get wrong.

The module exists so that the figures quoted for a substituted exposure track
can be reproduced. That makes its ranking the thing to test hardest: a rank
correlation computed with ties broken by array position reports a number that
depends on the order the antigens were listed in, and the quantities being
correlated here -- contact counts, copies of a chain -- are small integers
whose comparisons are mostly ties.
"""
import numpy as np
import pytest

from episieve import calibrate


def test_rankdata_averages_ties():
    # Four values, the middle two equal: they share ranks 2 and 3, so both are
    # 2.5. argsort(argsort(x)) would hand them 2 and 3 by position instead.
    assert list(calibrate.rankdata([10.0, 20.0, 20.0, 30.0])) == [1.0, 2.5, 2.5, 4.0]


def test_rankdata_handles_an_all_tied_input():
    assert list(calibrate.rankdata([5, 5, 5, 5])) == [2.5] * 4


def test_rankdata_is_independent_of_input_order():
    values = [3, 1, 1, 2, 3, 3, 0]
    ranks = dict(zip(values, calibrate.rankdata(values)))
    shuffled = [0, 3, 2, 1, 3, 1, 3]
    for v, r in zip(shuffled, calibrate.rankdata(shuffled)):
        assert r == ranks[v]


def test_spearman_is_one_for_a_monotone_relation():
    assert calibrate.spearman([1, 2, 3, 4], [10, 20, 30, 40]) == pytest.approx(1.0)
    assert calibrate.spearman([1, 2, 3, 4], [40, 30, 20, 10]) == pytest.approx(-1.0)


def test_spearman_matches_the_textbook_value_with_ties():
    # Pearson's r over averaged ranks is the definition of the coefficient
    # when ties are present, so the module must agree with it exactly.
    a = [1, 1, 2, 3, 3, 4]
    b = [2, 3, 3, 1, 5, 4]
    ra = calibrate.rankdata(a)
    rb = calibrate.rankdata(b)
    assert calibrate.spearman(a, b) == pytest.approx(np.corrcoef(ra, rb)[0, 1])


def test_spearman_refuses_a_constant_rather_than_dividing_by_zero():
    assert np.isnan(calibrate.spearman([1, 1, 1, 1], [1, 2, 3, 4]))


def test_tie_handling_changes_the_answer():
    """The naive ranking is not merely less tidy; it gives a different number.

    This is the defect the module was written to remove, so it is worth
    pinning: with ties present the two rankings disagree, which means a figure
    computed the naive way cannot be reproduced except by repeating the same
    mistake with the same input order.
    """
    copies = [1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 6, 9, 15]
    agreement = [0.849, 0.938, 0.798, 0.760, 0.773, 0.873, 0.703,
                 0.613, 0.749, 0.592, 0.690, 0.680, 0.672, 0.377, 0.431]
    naive = np.corrcoef(np.argsort(np.argsort(copies)).astype(float),
                        np.argsort(np.argsort(agreement)).astype(float))[0, 1]
    assert calibrate.spearman(copies, agreement) != pytest.approx(naive, abs=1e-6)


def _agreement(name, chains, rho, rho_gated=float("nan"), shared=400):
    return calibrate.Agreement(
        antigen=name, accession="P00000", pdb_id="1abc", chains=chains,
        expected_chains=None, conformation="unknown", shared=shared,
        rho=rho, shared_gated=shared, rho_gated=rho_gated,
        mean_plddt=85.0, model_plddt=75.0)


def test_kept_is_the_fraction_the_floor_leaves():
    row = _agreement("v/G", 1, 0.8)
    row.shared, row.shared_gated = 400, 300
    assert row.kept == pytest.approx(0.75)
    row.shared = 0
    assert row.kept == 0.0


def test_chain_correlation_has_the_sign_of_the_hypothesis():
    rows = [_agreement("a/A", 1, 0.90), _agreement("b/B", 1, 0.85),
            _agreement("c/C", 3, 0.70), _agreement("d/D", 9, 0.40)]
    rho, _, n = calibrate.chain_correlation(rows)
    assert n == 4
    assert rho < -0.9


def test_chain_correlation_declines_a_sample_too_small_to_rank():
    rho, gated, n = calibrate.chain_correlation(
        [_agreement("a/A", 1, 0.9), _agreement("b/B", 3, 0.5)])
    assert np.isnan(rho) and np.isnan(gated) and n == 2


def test_chain_correlation_ignores_a_missing_gated_figure():
    rows = [_agreement("a/A", 1, 0.90, 0.92), _agreement("b/B", 2, 0.80, 0.84),
            _agreement("c/C", 3, 0.70, float("nan")),
            _agreement("d/D", 9, 0.40, 0.42)]
    rho, gated, _ = calibrate.chain_correlation(rows)
    assert rho < 0 and gated < 0


def test_burial_gap_is_near_minus_far():
    b = calibrate.Burial(antigen="v/G", shared=800, rho_rsa=0.431,
                         rho_near=0.739, rho_far=0.503)
    assert b.gap == pytest.approx(0.236)


def _grid(spacing, length):
    """Residues on a line, so who is within the contact radius is known."""
    return {i: [np.array([i * spacing, 0.0, 0.0])] for i in range(1, length + 1)}


def test_split_burial_counts_only_within_the_radius():
    # 4 A apart, radius 10: each residue sees two on each side and no more.
    near, far, have = calibrate.split_burial(_grid(4.0, 9), 9)
    assert have.all()
    assert list(near) == [2, 3, 4, 4, 4, 4, 4, 3, 2]
    assert not far.any()


def test_split_burial_separates_a_distant_partner_in_sequence():
    # Two residues 60 positions apart in sequence, touching in space.
    positions = {1: [np.array([0.0, 0.0, 0.0])],
                 2: [np.array([4.0, 0.0, 0.0])],
                 61: [np.array([2.0, 2.0, 0.0])]}
    near, far, have = calibrate.split_burial(positions, 61)
    assert have[0] and have[1] and have[60]
    assert near[0] == 1.0 and far[0] == 1.0
    assert near[60] == 0.0 and far[60] == 2.0


def test_split_burial_uses_one_copy_per_position():
    """A second copy of the chain must not inflate a residue's contact count.

    The split describes a chain, and the comparison is against a single-chain
    model, so an entry holding three copies of the antigen may not report
    three times the neighbours.
    """
    one = {i: [np.array([i * 4.0, 0.0, 0.0])] for i in range(1, 6)}
    two = {i: [np.array([i * 4.0, 0.0, 0.0]),
               np.array([i * 4.0, 2.0, 0.0])] for i in range(1, 6)}
    assert list(calibrate.split_burial(one, 5)[0]) == \
        list(calibrate.split_burial(two, 5)[0])


def test_split_burial_reports_nothing_for_an_empty_structure():
    near, far, have = calibrate.split_burial({}, 10)
    assert not have.any() and not near.any() and not far.any()


def test_split_burial_marks_only_the_positions_it_has():
    positions = {2: [np.array([0.0, 0.0, 0.0])],
                 5: [np.array([4.0, 0.0, 0.0])]}
    _, _, have = calibrate.split_burial(positions, 6)
    assert list(have) == [False, True, False, False, True, False]


def test_the_reference_bands_are_the_published_ones():
    """The bands a figure is read against are quoted, so they are pinned.

    If the transfer calibration is ever re-measured these constants move with
    it, and this test is the reminder that the text quoting them moves too.
    """
    assert calibrate.BAND_SAME_STATE == 0.940
    assert calibrate.BAND_TRANSFER == 0.738
    assert calibrate.BAND_OTHER_STATE == 0.684


def test_pearson_matches_numpy_and_refuses_a_constant():
    a, b = [1.0, 2.0, 3.0, 4.0, 7.0], [2.0, 1.0, 4.0, 3.0, 9.0]
    assert calibrate.pearson(a, b) == pytest.approx(np.corrcoef(a, b)[0, 1])
    assert np.isnan(calibrate.pearson([2.0] * 4, a[:4]))


def test_the_transfer_pairs_are_distinct_and_well_formed():
    """The pair list is data, and a duplicate in it would weight one pair twice.

    It is also the list a median is taken over, so a pair appearing in both
    directions would double-count the same comparison.
    """
    seen = set()
    for source, target, label in calibrate.TRANSFER_PAIRS:
        assert source != target
        assert source.isalnum() and target.isalnum()
        assert label and not label.startswith(" ")
        assert (source, target) not in seen
        assert (target, source) not in seen
        seen.add((source, target))


def test_the_transfer_pairs_span_the_identity_range_they_claim_to():
    """Three relationship bands are named in the list's comment, so each has rows.

    The calibration's conclusion is that agreement does not follow identity.
    A list drawn from one band could not have reached it, and a later edit
    that quietly narrowed the list would invalidate the conclusion without
    changing a number.
    """
    labels = [label for _, _, label in calibrate.TRANSFER_PAIRS]
    assert sum("subgroup" in l or "vs" in l for l in labels) >= 4
    assert len(set(labels)) >= 10
    assert len(calibrate.TRANSFER_PAIRS) >= 18


def test_the_control_accessions_are_distinct():
    assert len(set(calibrate.CONTROL_ACCESSIONS)) == \
        len(calibrate.CONTROL_ACCESSIONS)


def _track(rsa, protrusion=None, modelled=None):
    """A minimal StructureTrack for the comparison arithmetic."""
    from episieve import structure

    rsa = np.asarray(rsa, dtype=float)
    return structure.StructureTrack(
        record=structure.StructureRecord(
            pdb_id="1abc", uniprot="P00000", title="", method="deposited",
            resolution=None, conformation="unknown"),
        rsa=rsa,
        protrusion=(np.asarray(protrusion, dtype=float)
                    if protrusion is not None else np.zeros(len(rsa))),
        bfactor=np.zeros(len(rsa)),
        modelled=(np.asarray(modelled, dtype=bool)
                  if modelled is not None else np.ones(len(rsa), dtype=bool)))


def _record(conformation="prefusion", chains=("A",)):
    from episieve import structure

    return structure.StructureRecord(
        pdb_id="1abc", uniprot="P00000", title="", method="deposited",
        resolution=None, conformation=conformation,
        target_chains=list(chains))


def test_compare_tracks_scores_only_the_shared_residues():
    """A residue one of the two structures does not model is not evidence.

    The last five positions here carry values that would wreck the
    correlation if they were scored; only one track models them, so they must
    not be.
    """
    shared = list(np.linspace(0.05, 0.95, 35))
    a = _track(shared + [0.1] * 5, modelled=[True] * 35 + [False] * 5)
    b = _track(shared + [0.9] * 5)
    out = calibrate._compare_tracks(
        "x", "P1", "P2", _record(), a, _record(), b, 0.8)
    assert out.compared == 35
    assert out.rho == pytest.approx(1.0)
    assert out.exposed_agreement == pytest.approx(1.0)
    assert out.mae == pytest.approx(0.0)


def test_compare_tracks_refuses_too_little_overlap():
    few = [True] * 5 + [False] * 5
    a = _track([0.3] * 10, modelled=few)
    b = _track([0.4] * 10, modelled=few)
    with pytest.raises(ValueError, match="in common"):
        calibrate._compare_tracks("x", "P1", "P2", _record(), a,
                                  _record(), b, 1.0)


def test_compare_tracks_records_state_and_assembly_separately():
    """The control's conclusion rests on these two flags being independent.

    State and chain count are different things, and the band quoted in the
    documentation is the split on state alone, so neither flag may stand in
    for the other.
    """
    rsa = list(np.linspace(0.0, 1.0, 40))
    a, b = _track(rsa), _track(rsa)
    same = calibrate._compare_tracks(
        "x", "P1", "P1", _record("prefusion", ("A", "B")), a,
        _record("prefusion", ("A", "B")), b, 1.0)
    assert same.same_state and same.same_assembly
    mixed = calibrate._compare_tracks(
        "x", "P1", "P1", _record("prefusion", ("A", "B")), a,
        _record("postfusion", ("A", "B")), b, 1.0)
    assert not mixed.same_state and mixed.same_assembly
    other = calibrate._compare_tracks(
        "x", "P1", "P1", _record("prefusion", ("A",)), a,
        _record("prefusion", ("A", "B")), b, 1.0)
    assert other.same_state and not other.same_assembly


def test_protrusion_agreement_skips_residues_without_a_value():
    rsa = list(np.linspace(0.0, 1.0, 40))
    prot = list(np.linspace(0.0, 1.0, 40))
    bad = list(prot)
    bad[:5] = [float("nan")] * 5
    out = calibrate._compare_tracks(
        "x", "P1", "P2", _record(), _track(rsa, prot),
        _record(), _track(rsa, bad), 1.0)
    assert out.rho_protrusion == pytest.approx(1.0)


def test_protrusion_agreement_is_nan_when_too_few_residues_have_one():
    rsa = list(np.linspace(0.0, 1.0, 40))
    none = [float("nan")] * 40
    out = calibrate._compare_tracks(
        "x", "P1", "P2", _record(), _track(rsa, rsa),
        _record(), _track(rsa, none), 1.0)
    assert np.isnan(out.rho_protrusion)
