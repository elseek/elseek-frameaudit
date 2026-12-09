# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The statistics that decide whether two features are one measurement.

A high correlation is not the answer, so these tests fix what the module has
to establish instead: that a feature adding nothing out of sample is reported
as adding nothing, and that a feature carrying signal beyond the first is not
hidden by the control.
"""

import math

import numpy as np
import pytest

from episieve import featscore as fs


def _antigen(name, *, n=200, seed=0, signal=1.0, noise=1.0, redundant=True):
    """One antigen where rsa carries the signal and a second feature may not."""
    rng = np.random.default_rng(seed)
    rsa = rng.uniform(0.0, 1.0, n)
    epitope = rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(signal * (rsa - 0.6) * 8)))
    if redundant:
        other = rsa + rng.normal(scale=0.02, size=n)
    else:
        other = rng.normal(size=n) + 2.0 * epitope * noise
    return fs.AntigenFeatures(
        antigen=name, pdb_id=name[:4], chain="A",
        values={"rsa": rsa, "other": other},
        epitope=epitope,
        surface=np.ones(n, dtype=bool))


# --- bookkeeping that must not go wrong silently -------------------------

def test_a_feature_of_the_wrong_length_is_refused_at_construction():
    with pytest.raises(ValueError, match="3 values for 2 residues"):
        fs.AntigenFeatures(antigen="x", pdb_id="1abc", chain="A",
                           values={"rsa": np.zeros(3)},
                           epitope=np.zeros(2, bool),
                           surface=np.zeros(2, bool))


def test_the_published_direction_is_applied_once_and_in_advance():
    d = fs.AntigenFeatures(
        antigen="x", pdb_id="1abc", chain="A",
        values={"rsa": np.array([0.1, 0.9]), "hse_up": np.array([3.0, 9.0])},
        epitope=np.array([False, True]), surface=np.ones(2, bool))
    assert fs.DIRECTION["hse_up"] == -1, "a buried residue has more above it"
    assert d.oriented("hse_up").tolist() == [-3.0, -9.0]
    assert d.oriented("rsa").tolist() == [0.1, 0.9]


def test_a_feature_pointing_the_wrong_way_is_reported_below_half():
    """Not reversed to look better: the sign was fixed from the source."""
    rng = np.random.default_rng(1)
    rsa = rng.uniform(size=300)
    d = fs.AntigenFeatures(antigen="x", pdb_id="1abc", chain="A",
                           values={"rsa": rsa},
                           epitope=rsa < 0.3,           # the opposite claim
                           surface=np.ones(300, bool))
    s = fs.score_feature(d, "rsa", stratified=False)
    assert s.auc < 0.2


def test_missing_values_leave_the_residue_out_rather_than_scoring_as_zero():
    x = np.array([0.1, 0.2, np.nan, 0.9, 0.8])
    d = fs.AntigenFeatures(antigen="x", pdb_id="1abc", chain="A",
                           values={"rsa": x},
                           epitope=np.array([False, False, True, True, True]),
                           surface=np.ones(5, bool))
    s = fs.score_feature(d, "rsa", stratified=False)
    assert (s.n_positive, s.n_negative) == (2, 2)


def test_stratifying_restricts_the_comparison_to_the_surface():
    n = 100
    surface = np.zeros(n, bool)
    surface[:40] = True
    epitope = np.zeros(n, bool)
    epitope[:10] = True
    d = fs.AntigenFeatures(antigen="x", pdb_id="1abc", chain="A",
                           values={"rsa": np.linspace(0, 1, n)},
                           epitope=epitope, surface=surface)
    whole = fs.score_feature(d, "rsa", stratified=False)
    strat = fs.score_feature(d, "rsa", stratified=True)
    assert whole.n_negative == 90
    assert strat.n_negative == 30


# --- deciles ------------------------------------------------------------

def test_deciles_are_quantiles_so_both_classes_can_occupy_a_stratum():
    skewed = np.concatenate([np.zeros(90), np.linspace(0.5, 1.0, 10)])
    idx = fs.deciles(skewed)
    assert idx.max() >= 1, "equal-width bins would put everything in one"
    assert len(np.unique(idx)) > 1


def test_a_missing_covariate_gets_its_own_stratum_and_contributes_nothing():
    v = np.array([0.1, 0.2, 0.3, np.nan])
    idx = fs.deciles(v, bins=2)
    assert idx[3] == -1
    assert idx[3] not in idx[:3]


# --- the redundancy question -------------------------------------------

def test_a_redundant_feature_adds_nothing_out_of_sample():
    data = [_antigen(f"ag{i}", seed=i, redundant=True) for i in range(8)]
    mean, _ = fs.correlation_matrix(data, ["rsa", "other"], stratified=False)
    assert mean[0, 1] > 0.9, "the two are nearly the same measurement"

    gains = fs.incremental_auc(data, ["rsa"], "other", stratified=False)
    assert len(gains) == len(data)
    delta = float(np.mean([full - base for _, base, full in gains]))
    assert abs(delta) < 0.02, "a redundant feature must not appear to help"

    scored = [fs.score_feature(d, "other", stratified=False, control="rsa")
              for d in data]
    assert abs(float(np.nanmean([s.partial_rho for s in scored]))) < 0.15


def test_a_feature_with_its_own_signal_survives_the_control_and_adds():
    data = [_antigen(f"ag{i}", seed=100 + i, redundant=False) for i in range(8)]
    mean, _ = fs.correlation_matrix(data, ["rsa", "other"], stratified=False)
    # The two do correlate, because both track the label, but not at the 0.9
    # of the redundant case. That a moderate correlation is compatible with an
    # independent contribution is the reason correlation cannot settle this.
    assert 0.3 < abs(mean[0, 1]) < 0.7

    gains = fs.incremental_auc(data, ["rsa"], "other", stratified=False)
    delta = float(np.mean([full - base for _, base, full in gains]))
    assert delta > 0.05, "a feature with its own signal has to show a gain"

    scored = [fs.score_feature(d, "other", stratified=False, control="rsa")
              for d in data]
    assert float(np.nanmean([s.partial_rho for s in scored])) > 0.2
    assert float(np.nanmean([s.conditional_auc for s in scored])) > 0.6


def test_the_gain_is_measured_without_the_antigen_it_is_scored_on():
    """An in-sample fit would make any added column look like a gain."""
    data = [_antigen(f"ag{i}", seed=200 + i, redundant=True) for i in range(6)]
    noisy = []
    for i, d in enumerate(data):
        rng = np.random.default_rng(900 + i)
        vals = dict(d.values)
        vals["junk"] = rng.normal(size=len(d.epitope))
        noisy.append(fs.AntigenFeatures(
            antigen=d.antigen, pdb_id=d.pdb_id, chain=d.chain, values=vals,
            epitope=d.epitope, surface=d.surface))
    gains = fs.incremental_auc(noisy, ["rsa"], "junk", stratified=False)
    delta = float(np.mean([full - base for _, base, full in gains]))
    assert delta < 0.02, "pure noise cannot be worth more than a hundredth"


def test_partial_spearman_matches_the_plain_one_when_nothing_is_controlled():
    rng = np.random.default_rng(3)
    x = rng.normal(size=50)
    y = x + rng.normal(scale=0.5, size=50)
    z = rng.normal(size=50)
    from episieve.calibrate import spearman
    assert fs.partial_spearman(x, y, z) == pytest.approx(spearman(x, y),
                                                         abs=0.12)


def test_partial_spearman_is_nan_rather_than_a_number_without_spread():
    assert np.isnan(fs.partial_spearman([1.0, 1.0, 1.0], [1.0, 2.0, 3.0],
                                        [1.0, 2.0, 3.0]))


# --- the summary --------------------------------------------------------

def test_the_summary_averages_over_antigens_and_reports_the_denominator():
    data = [_antigen(f"ag{i}", seed=i, n=50 + 10 * i) for i in range(5)]
    scored = [fs.score_feature(d, "rsa", stratified=False, control=None)
              for d in data]
    out = fs.summarise(scored)["rsa"]
    assert out["n_antigens"] == 5
    assert out["auc"] == pytest.approx(float(np.mean([s.auc for s in scored])))
    assert out["auc_sd"] > 0
    assert out["n_residues"] == sum(s.n_positive + s.n_negative for s in scored)


def test_every_feature_names_the_paper_it_came_from():
    for name in fs.DIRECTION:
        assert name in fs.SOURCES, f"{name} has no source"
        introduced, carried = fs.SOURCES[name]
        assert introduced or carried, f"{name} names neither"


def test_every_feature_the_tables_carry_has_a_declared_direction():
    """The guard has to be on what is built, not on what is remembered.

    ``DIRECTION`` is consulted by name at scoring time, and a feature absent
    from it is scored as though its source claimed epitopes score higher. That
    is a silent assumption about a published claim, so the feature table's own
    output is the list that must be covered.
    """
    from episieve import featurise

    produced = {"rsa", "ellipsoid_pi", "cx", "hse_up", "hse_down",
                "hse_discotope2", "bfactor", "bfactor_z"}
    produced |= set(featurise.PROPENSITY)
    missing = sorted(produced - set(fs.DIRECTION))
    assert not missing, f"no declared direction: {missing}"


def test_rsa_is_in_the_surface_comparison_by_construction():
    """The incumbent measure cannot be left out of the matrix by accident."""
    assert fs.SURFACE_FEATURES[0] == "rsa"
    assert fs.CONTROL == "rsa"
    for name in ("ellipsoid_pi", "cx", "hse_discotope2"):
        assert name in fs.SURFACE_FEATURES
    assert len(set(fs.SURFACE_FEATURES)) == 4


def test_the_matrix_defaults_to_those_four_and_to_the_surface():
    import inspect
    sig = inspect.signature(fs.correlation_matrix)
    assert sig.parameters["features"].default == fs.SURFACE_FEATURES
    assert sig.parameters["stratified"].default is True


def test_the_two_sided_sign_test_is_exact_at_small_counts():
    # 1 of 10 in one direction: the two-sided p is the sum of every outcome
    # at most as likely as 1 or 9, which is 2 * (1 + 10) / 1024.
    assert fs.binom_two_sided(1, 10) == pytest.approx(22 / 1024)
    assert fs.binom_two_sided(5, 10) == pytest.approx(1.0)
    assert fs.binom_two_sided(0, 1) == pytest.approx(1.0)
    assert math.isnan(fs.binom_two_sided(0, 0))


def test_holm_is_monotone_and_never_below_bonferroni_at_the_smallest():
    pairs = [("a", 0.001), ("b", 0.02), ("c", 0.04), ("d", 0.5)]
    adj = fs.holm(pairs)
    assert adj[0] == pytest.approx(0.004)
    assert adj == sorted(adj)
    assert all(a >= p for a, (_, p) in zip(adj, pairs))


def test_the_cluster_mean_counts_a_case_once_however_many_sides_it_has():
    # Two cases, one with two sides and one with one. The unweighted mean over
    # sides would be 8/3; counting each case once gives 2.5.
    out = fs.cluster_mean([1.0, 5.0, 2.0], ["x", "x", "y"])
    assert out["mean"] == pytest.approx(2.5)
    assert out["clusters"] == 2
    assert out["n"] == 3


def test_the_cluster_mean_follows_the_clustering_not_the_values():
    # The same six numbers, clustered two ways, giving the same mean and two
    # different intervals. Where each case holds one high and one low value
    # the case means agree and nothing is left to vary; where a case holds two
    # values alike, the disagreement is between cases and the interval shows
    # it. A variance computed over sides could not tell the two apart.
    values = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
    balanced = fs.cluster_mean(values, ["a", "b", "c", "a", "b", "c"])
    separated = fs.cluster_mean(values, ["a", "a", "b", "b", "c", "c"])
    assert balanced["mean"] == pytest.approx(separated["mean"])
    assert balanced["se"] == pytest.approx(0.0)
    assert separated["se"] == pytest.approx(0.2886751, rel=1e-5)


def test_the_cluster_mean_reports_no_interval_for_one_case():
    out = fs.cluster_mean([1.0, 2.0], ["only", "only"])
    assert out["mean"] == pytest.approx(1.5)
    assert out["clusters"] == 1
    assert math.isnan(out["se"])
