# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Escape annotations: the label set, the filter and the arithmetic on both.

The records these tests stand in for are IEDB discontinuous B-cell epitopes.
Two populations live in that query and the whole point of the code under test
is to keep them apart: a record that cites a PDB entry is an antibody footprint
read off a solved complex, and a record that cites none was produced by
mutagenesis or escape selection. The first says where an antibody reached; only
the second says the virus can change there.
"""

import numpy as np
import pytest

from episieve import benchmark as bm
from episieve import escape, iedb

SEQ = ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKAL"
       "PDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMG"
       "DGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRE")


def _row(residues, *, pdb=None, measures=("Positive",)):
    return {
        "structure_descriptions": [", ".join(residues)],
        "qualitative_measures": list(measures),
        "pdb_ids": list(pdb) if pdb else [],
        "receptor_names": ["mAb"],
    }


def _tokens(positions):
    return [f"{SEQ[p - 1]}{p}" for p in positions]


# --------------------------------------------------------------------------
# The shared IEDB helpers.
# --------------------------------------------------------------------------

def test_residue_tokens_reads_one_letter_and_position():
    row = _row(["M1", "K2", "T3"])
    assert iedb.residue_tokens(row) == [("M", 1), ("K", 2), ("T", 3)]


def test_residue_tokens_ignores_anything_that_is_not_a_residue():
    row = _row(["M1", "chain A", "X999x", "K2"])
    assert iedb.residue_tokens(row) == [("M", 1), ("K", 2)]


def test_best_offset_finds_a_uniform_renumbering():
    # A record numbered on a mature chain that starts 17 residues in.
    shifted = [(SEQ[p - 1], p - 17) for p in (30, 40, 50, 60)]
    offset, agreement = iedb.best_offset(shifted, SEQ)
    assert offset == 17
    assert agreement == pytest.approx(1.0)


def test_best_offset_reports_poor_agreement_rather_than_forcing_a_shift():
    # Residues that match nothing anywhere: the caller must be able to see it.
    bogus = [("W", 3), ("W", 4), ("W", 5), ("W", 6)]
    _, agreement = iedb.best_offset(bogus, SEQ)
    assert agreement < iedb.MIN_AGREEMENT


def test_has_structure_separates_the_two_populations():
    assert iedb.has_structure(_row(["M1"], pdb=["7dwy"]))
    assert not iedb.has_structure(_row(["M1"]))


def test_is_positive_accepts_the_graded_positive_measures():
    for m in ("Positive", "Positive-Low", "Positive-High"):
        assert iedb.is_positive(_row(["M1"], measures=(m,)))
    assert not iedb.is_positive(_row(["M1"], measures=("Negative",)))


# --------------------------------------------------------------------------
# The benchmark label set.
# --------------------------------------------------------------------------

def test_escape_labels_keep_only_records_without_a_cited_structure():
    rows = [
        _row(_tokens([10, 11, 12])),                      # escape annotation
        _row(_tokens([50, 51]), pdb=["7dwy"]),            # footprint, skipped
    ]
    labels = bm.escape_labels(SEQ, rows, "TEST")
    assert labels.n_records == 1
    assert labels.n_with_structure == 1
    assert list(np.flatnonzero(labels.positive) + 1) == [10, 11, 12]


def test_escape_labels_reject_a_record_that_cannot_be_renumbered():
    rows = [_row(_tokens([10, 11])), _row(["W3", "W4", "W5"])]
    labels = bm.escape_labels(SEQ, rows, "TEST")
    assert labels.n_records == 1
    assert labels.n_discarded == 1


def test_escape_labels_count_a_shifted_record_as_shifted():
    rows = [_row([f"{SEQ[p - 1]}{p - 17}" for p in (30, 40, 50, 60)])]
    labels = bm.escape_labels(SEQ, rows, "TEST")
    assert labels.n_shifted == 1
    assert list(np.flatnonzero(labels.positive) + 1) == [30, 40, 50, 60]


def test_escape_labels_refuse_an_antigen_with_nothing_mappable():
    with pytest.raises(bm.BenchmarkUnavailable):
        bm.escape_labels(SEQ, [_row(_tokens([10]), pdb=["7dwy"])], "TEST")


def test_escape_labels_treat_every_position_as_evaluable():
    labels = bm.escape_labels(SEQ, [_row(_tokens([10, 11]))], "TEST")
    # Unlike a footprint set there is no "tested and not contacted" class, and
    # the summary has to say so rather than let a reader assume one.
    assert labels.evaluable.all()
    assert "untested" in labels.summary()


# --------------------------------------------------------------------------
# Scoring tracks against the labels.
# --------------------------------------------------------------------------

def _labels(positions, length=len(SEQ)):
    lab = bm.EscapeLabels(uniprot="TEST", length=length,
                          positive=np.zeros(length, dtype=bool),
                          n_records=1, median_record=1.0)
    lab.positive[np.array(positions) - 1] = True
    return lab


def test_a_track_that_marks_the_annotated_positions_scores_above_chance():
    lab = _labels(list(range(10, 60)))
    track = np.zeros(lab.length)
    track[9:59] = 1.0
    ev = bm.evaluate_escape({"perfect": track}, lab)
    assert ev.results["perfect"]["roc_auc"] == pytest.approx(1.0)


def _run_stub(cons):
    n = len(SEQ)

    class _Topology:
        def accessible_mask(self):
            return np.ones(n, dtype=bool)

    class _Run:
        class profiles:
            sequence = SEQ
            combined = np.zeros(n)
            hydropathy = np.zeros(n)
            z_profiles = {"emini": np.zeros(n)}

        class conservation:
            pass

        topology = _Topology()
        shield = None
        drift = None
        structure = None

    _Run.conservation.conservation = cons
    _Run.conservation.variability = 1.0 - cons
    return _Run()


def test_the_complementary_track_is_reported_so_the_sign_is_explicit():
    cons = np.linspace(0.0, 1.0, len(SEQ))
    tracks = bm.escape_tracks(_run_stub(cons))
    # A conservation track that scores below 0.5 is the result the tool's
    # premise predicts, and a table of sub-0.5 numbers reads as failure unless
    # the complement is printed beside it.
    assert "variability (1 - conservation)" in tracks
    np.testing.assert_allclose(tracks["variability (1 - conservation)"],
                               1.0 - cons)
    np.testing.assert_allclose(tracks["conservation"], cons)


# --------------------------------------------------------------------------
# The epitope-level test.
# --------------------------------------------------------------------------

class _Ep:
    def __init__(self, start, end, conservation=1.0):
        self.start, self.end, self.conservation = start, end, conservation


def test_avoidance_measures_the_density_of_the_reported_spans():
    lab = _labels([10, 11, 12, 13])
    av = bm.escape_avoidance([_Ep(10, 19)], lab, n_draws=200)
    assert av.n_residues == 10
    assert av.observed == pytest.approx(0.4)


def test_avoidance_uniform_null_is_the_whole_chain_density():
    lab = _labels(list(range(1, 20)))
    av = bm.escape_avoidance([_Ep(1, 10)], lab, n_draws=200)
    # Every window of ten is averaged, so the null sits near the chain-wide
    # share of annotated positions rather than at the observed span's value.
    assert av.uniform < av.observed
    assert 0.0 < av.uniform < 1.0


def test_avoidance_reports_both_permutation_tails():
    lab = _labels(list(range(1, 60)))
    av = bm.escape_avoidance([_Ep(1, 20)], lab, n_draws=500)
    assert 0.0 < av.uniform_p <= 1.0
    assert 0.0 < av.uniform_p_enriched <= 1.0
    # A one-sided table would report an enriched shortlist as a reassuring
    # p-value; both tails are printed to make that impossible.
    assert "p(enriched)" in av.table()


def test_avoidance_refuses_spans_that_are_not_on_the_reference():
    lab = _labels([10])
    with pytest.raises(bm.BenchmarkUnavailable):
        bm.escape_avoidance([_Ep(10_000, 10_010)], lab, n_draws=50)


def test_avoidance_without_a_structure_leaves_the_matched_null_absent():
    lab = _labels([10, 11])
    av = bm.escape_avoidance([_Ep(5, 20)], lab, n_draws=100)
    assert av.matched is None
    assert av.matched_ratio is None
    assert "unavailable (no structure)" in av.table()


def test_avoidance_matched_null_uses_the_accessibility_decile():
    # Accessibility falls along the chain and the annotations sit at the
    # exposed end, which is the real confound: escape mapping and this tool
    # both aim at exposed surface, so a null drawn anywhere understates what
    # an equally exposed window would have contained.
    n = len(SEQ)
    lab = _labels(list(range(1, 40)), length=n)
    rsa = np.linspace(0.9, 0.02, n)
    av = bm.escape_avoidance([_Ep(1, 20)], lab, rsa=rsa,
                             modelled=np.ones(n, dtype=bool), n_draws=1000)
    assert av.matched is not None
    assert av.matched > av.uniform
    assert av.matched_ratio == pytest.approx(av.observed / av.matched)


# --------------------------------------------------------------------------
# The filter.
# --------------------------------------------------------------------------

def test_sites_use_only_the_records_without_a_cited_structure():
    rows = [_row(_tokens([10, 11])), _row(_tokens([50]), pdb=["7dwy"])]
    sites = escape.sites_from_rows(SEQ, rows, "TEST")
    assert sites.positions == {10, 11}
    assert sites.n_records == 1


def test_sites_ignore_records_reported_negative():
    rows = [_row(_tokens([10]), measures=("Negative",))]
    sites = escape.sites_from_rows(SEQ, rows, "TEST")
    assert not sites.available


def test_fraction_and_count_are_measured_over_the_region():
    rows = [_row(_tokens([10, 11, 12]))]
    sites = escape.sites_from_rows(SEQ, rows, "TEST")
    assert sites.count(10, 19) == 3
    assert sites.fraction(10, 19) == pytest.approx(0.3)
    assert sites.fraction(30, 39) == 0.0


def test_the_default_fraction_admits_one_position_in_six():
    rows = [_row(_tokens([10]))]
    sites = escape.sites_from_rows(SEQ, rows, "TEST")
    assert not sites.excludes(10, 21)     # 1 of 12
    assert sites.excludes(10, 14)         # 1 of 5


def test_a_zero_fraction_excludes_any_annotated_residue():
    rows = [_row(_tokens([10]))]
    sites = escape.sites_from_rows(SEQ, rows, "TEST", max_fraction=0.0)
    assert sites.excludes(10, 60)


def test_partition_keeps_everything_when_no_record_exists():
    sites = escape.EscapeSites(uniprot="TEST", length=len(SEQ))
    keep, drop = escape.partition([_Ep(1, 10), _Ep(20, 30)], sites)
    assert len(keep) == 2 and not drop
    # An unmapped antigen is unstudied, not safe, and the summary must say so
    # rather than read as a clean bill of health.
    assert "unstudied rather than safe" in sites.summary()


def test_partition_splits_on_the_fraction():
    rows = [_row(_tokens(list(range(20, 31))))]
    sites = escape.sites_from_rows(SEQ, rows, "TEST")
    keep, drop = escape.partition([_Ep(1, 11), _Ep(20, 30)], sites)
    assert [e.start for e in keep] == [1]
    assert [e.start for e in drop] == [20]


def test_fetch_sites_survives_an_antigen_iedb_does_not_hold(monkeypatch):
    def _boom(*a, **kw):
        raise iedb.IEDBUnavailable("nothing for TEST")

    monkeypatch.setattr(iedb, "fetch_discontinuous", _boom)
    sites = escape.fetch_sites("TEST", SEQ)
    # A panel screen must not stop because one antigen is unmapped.
    assert not sites.available
    assert escape.partition([_Ep(1, 10)], sites)[0]


# --------------------------------------------------------------------------
# The conservation floor: a constraint, not a reweighting.
# --------------------------------------------------------------------------

def test_the_conservation_floor_removes_regions_rather_than_reordering_them():
    from episieve import score as score_mod
    from episieve.bcell import profile
    from episieve.catalog import Antigen, Virus
    from episieve.conservation import ConservationTrack
    from episieve.topology import Topology

    n = len(SEQ)
    profiles = profile(SEQ)
    cons = np.full(n, 0.99)
    cons[30:60] = 0.80          # one variable stretch
    track = ConservationTrack(
        reference_id="ref", reference_seq=SEQ, depth=10, effective_depth=10.0,
        weighting="test",
        entropy=np.zeros(n), conservation=cons, consensus=list(SEQ),
        consensus_frac=np.full(n, 0.99), identity=np.full(n, 0.99),
        gap_frac=np.zeros(n), variability=np.ones(n), method="test")
    topo = Topology(zones=["ecto"] * n, hydropathy=np.zeros(n), source="test")
    virus = Virus(key="t", name="T", organism="T", taxid=1, family="T",
                  antigens=[])
    antigen = Antigen(gene="G", name="G", reference="ref", role="surface")

    class _Reg:
        def __init__(self, start, end):
            self.start, self.end = start, end
            self.peptide = SEQ[start - 1:end]
            self.conservation = None
            self.identity = None
            self.combined = 1.0
            self.hydropathy = -0.5
            self.n_methods_supporting = 3
            self.source = "test"
            self.scores = {}

    regions = [_Reg(5, 20), _Reg(35, 50)]
    kwargs = dict(require_accessible=False)
    both = score_mod.score_epitopes(virus, antigen, regions, profiles, track,
                                    topo, None, **kwargs)
    assert {e.start for e in both} == {5, 35}

    floored = score_mod.score_epitopes(virus, antigen, regions, profiles,
                                       track, topo, None,
                                       min_conservation=0.95, **kwargs)
    assert {e.start for e in floored} == {5}
    # The survivor is unchanged: a floor does not renormalise the score of
    # what it keeps, which is what distinguishes it from raising the weight.
    kept = next(e for e in both if e.start == 5)
    assert floored[0].composite == pytest.approx(kept.composite)


# --------------------------------------------------------------------------
# The biological assembly, as a selection criterion.
# --------------------------------------------------------------------------

def test_every_stated_oligomer_is_a_plausible_homo_oligomer():
    from episieve import catalog

    for key, n in catalog.OLIGOMER.items():
        assert "/" in key
        assert isinstance(n, int)
        # A homo-oligomer of one is a monomer and would be recorded as such;
        # nothing in this catalogue is stated above a hexamer.
        assert 2 <= n <= 6
        virus_key, gene = key.split("/", 1)
        virus = catalog.VIRUSES[virus_key]
        assert virus.antigen(gene) is not None


def test_the_stated_oligomer_reaches_the_antigen_record():
    from episieve import catalog

    virus = catalog.VIRUSES["sars2"]
    spike = virus.antigen("S")
    assert spike.oligomer == 3                       # "Homotrimer"
    assert catalog.oligomer_for(virus, spike) == 3
    # The nucleoprotein's annotation gives three stoichiometries, so no number
    # is entered rather than one guessed.
    assert catalog.oligomer_for(virus, virus.antigen("N")) is None


def test_coverage_is_compared_in_bands_so_assembly_can_decide(monkeypatch):
    from episieve import structure as st

    entries = [
        # Three more ordered residues, but six chains where three are stated.
        {"pdb_id": "aaaa", "chains": ["A"], "resolution": 3.0,
         "n_chains": 6, "coverage": 1003, "method": "X-ray diffraction"},
        {"pdb_id": "bbbb", "chains": ["A"], "resolution": 3.0,
         "n_chains": 3, "coverage": 1000, "method": "X-ray diffraction"},
    ]
    monkeypatch.setattr(st, "list_structures", lambda acc: entries)
    monkeypatch.setattr(st, "_entry_metadata",
                        lambda pid: {"title": "", "publication": ""})

    plain = st.select_structure("TEST")
    assert plain.pdb_id == "aaaa"                    # residue count wins
    informed = st.select_structure("TEST", expected_chains=3)
    assert informed.pdb_id == "bbbb"                 # assembly wins the band
    assert informed.expected_chains == 3


def test_a_real_coverage_difference_still_outranks_assembly(monkeypatch):
    from episieve import structure as st

    entries = [
        {"pdb_id": "aaaa", "chains": ["A"], "resolution": 3.0,
         "n_chains": 6, "coverage": 1000, "method": "X-ray diffraction"},
        # The right assembly over a third as much of the protein: taking this
        # would leave two thirds of the antigen unmeasured, which no accuracy
        # on the rest makes up for.
        {"pdb_id": "bbbb", "chains": ["A"], "resolution": 3.0,
         "n_chains": 3, "coverage": 340, "method": "X-ray diffraction"},
    ]
    monkeypatch.setattr(st, "list_structures", lambda acc: entries)
    monkeypatch.setattr(st, "_entry_metadata",
                        lambda pid: {"title": "", "publication": ""})
    assert st.select_structure("TEST", expected_chains=3).pdb_id == "aaaa"


def test_the_record_says_how_much_of_the_assembly_the_entry_holds():
    from episieve.structure import StructureRecord

    rec = StructureRecord(pdb_id="1abc", uniprot="TEST", title="", method="EM",
                          resolution=3.1, conformation="prefusion",
                          target_chains=["A", "B", "C"], n_modelled=454,
                          coverage=(19, 482), expected_chains=3)
    assert "3 target chain(s) of a stated 3" in rec.describe()
    bare = StructureRecord(pdb_id="1abc", uniprot="TEST", title="", method="EM",
                           resolution=3.1, conformation="unknown",
                           target_chains=["A"], n_modelled=100,
                           coverage=(1, 100))
    assert "of a stated" not in bare.describe()


# --------------------------------------------------------------------------
# Pooling across antigens.
# --------------------------------------------------------------------------

def _avoidance(n, positives, spans, rsa=None, draws=200):
    lab = bm.EscapeLabels(
        uniprot="X", length=n,
        positive=np.array([i in set(positives) for i in range(n)], dtype=bool),
        n_records=len(positives))
    eps = [_Ep(s, e) for s, e in spans]
    return bm.escape_avoidance(eps, lab, rsa=rsa,
                               modelled=None if rsa is None
                               else np.ones(n, dtype=bool),
                               n_draws=draws, seed=0)


def test_pooling_sums_the_residues_and_the_epitopes():
    a = _avoidance(300, range(0, 60), [(10, 19), (100, 109)])
    b = _avoidance(400, range(0, 80), [(50, 59)])
    pool = bm.pool_escape_avoidance([a, b])
    assert pool.n_antigens == 2
    assert pool.n_epitopes == 3
    assert pool.n_residues == a.n_residues + b.n_residues


def test_the_pooled_density_is_the_residue_weighted_mean():
    a = _avoidance(300, range(0, 60), [(10, 19), (100, 109)])
    b = _avoidance(400, range(0, 80), [(50, 59)])
    pool = bm.pool_escape_avoidance([a, b])
    expected = ((a.observed * a.n_residues + b.observed * b.n_residues)
                / (a.n_residues + b.n_residues))
    assert pool.observed == pytest.approx(expected)


def test_the_matched_null_is_pooled_only_over_antigens_that_have_one():
    # Pooling an observed density taken over every antigen against a null
    # taken over the structured subset is the mismatch this test forbids.
    rsa = np.linspace(0.0, 1.0, 300)
    a = _avoidance(300, range(0, 60), [(10, 19), (100, 109)], rsa=rsa)
    b = _avoidance(400, range(0, 80), [(50, 59)])            # no structure
    pool = bm.pool_escape_avoidance([a, b])
    assert pool.n_antigens == 2
    assert pool.m_antigens == 1
    assert pool.m_residues == a.n_residues
    assert pool.m_observed == pytest.approx(a.observed)
    assert "matched null over 1 antigen(s)" in pool.table()


def test_pooling_refuses_antigens_drawn_a_different_number_of_times():
    a = _avoidance(300, range(0, 60), [(10, 19)], draws=200)
    b = _avoidance(300, range(0, 60), [(20, 29)], draws=400)
    with pytest.raises(bm.BenchmarkUnavailable):
        bm.pool_escape_avoidance([a, b])


def test_pooling_nothing_is_an_error_not_an_empty_result():
    with pytest.raises(bm.BenchmarkUnavailable):
        bm.pool_escape_avoidance([])


def test_a_pooled_test_is_tighter_than_either_antigen_alone():
    # The point of pooling: the same density shift against a wider null.
    # With labels dense at the chain start and epitopes placed there, both
    # antigens are enriched, and the pooled enrichment tail is at least as
    # small as the larger of the two.
    a = _avoidance(600, range(0, 120), [(10, 29)], draws=2000)
    b = _avoidance(600, range(0, 120), [(30, 49)], draws=2000)
    pool = bm.pool_escape_avoidance([a, b])
    assert pool.uniform_ratio > 1.0
    assert pool.uniform_p_enriched <= max(a.uniform_p_enriched,
                                          b.uniform_p_enriched)


def test_the_analytic_uniform_expectation_matches_the_drawn_null():
    # The two are the same quantity computed two ways, so they must agree to
    # within Monte Carlo error. They did not when the analytic one averaged
    # over spans instead of over residues: a 25-residue candidate and an
    # 8-residue one counted equally.
    rng = np.random.default_rng(7)
    n = 500
    pos = rng.choice(n, size=120, replace=False)
    av = _avoidance(n, pos, [(10, 34), (100, 107), (200, 219)], draws=20000)
    # Re-derive the drawn mean from the stored totals.
    drawn = float((av.uniform_draws / av.draw_weight).mean())
    assert av.uniform == pytest.approx(drawn, abs=0.01)


def test_a_mix_of_window_widths_weights_by_residue_not_by_candidate():
    # One long candidate on a dense region and one short candidate on a sparse
    # one: the expectation must lean towards the long one.
    n = 400
    pos = list(range(0, 100))
    av = _avoidance(n, pos, [(1, 25), (300, 307)], draws=4000)
    long_only = _avoidance(n, pos, [(1, 25)], draws=4000)
    short_only = _avoidance(n, pos, [(300, 307)], draws=4000)
    assert (av.uniform == pytest.approx(
        (long_only.uniform * 25 + short_only.uniform * 8) / 33, abs=1e-9))
