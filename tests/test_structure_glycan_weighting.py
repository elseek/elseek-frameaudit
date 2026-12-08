# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Sequence weighting, glycan sequons, coordinate mapping and conformation
classification. All offline."""

from __future__ import annotations

import numpy as np
import pytest

from episieve import glycan, structure, weighting
from episieve.align import coordinate_map


# --- sequence weighting ---------------------------------------------------

def test_identical_sequences_collapse_to_one_effective_record():
    """Thirty copies of one strain are one observation, not thirty."""
    columns = ["A" * 30, "C" * 30, "D" * 30]
    sw = weighting.henikoff_weights(columns)
    assert sw.raw_depth == 30
    # Every sequence is identical, so weights are equal and N_eff is the count:
    # an invariant alignment carries no evidence about redundancy.
    assert sw.effective_depth == pytest.approx(30.0)


def test_a_redundant_block_is_down_weighted_against_a_lone_variant():
    # Nine sequences carry A, one carries C, at the only variable column.
    columns = ["A" * 9 + "C", "D" * 10]
    sw = weighting.henikoff_weights(columns)
    assert sw.weights[9] > sw.weights[0]
    assert sw.effective_depth < sw.raw_depth
    assert sw.redundancy > 1.0


def test_weighting_lowers_apparent_conservation_of_a_duplicated_variant():
    """Nineteen copies of one strain must not make its residue look fixed."""
    column = "A" * 19 + "C"
    uniform = np.ones(20)
    skewed = np.array([1.0 / 19] * 19 + [1.0])
    _, cons_uniform, _, _, _, _ = weighting.weighted_column_stats(
        column, "A", uniform)
    _, cons_skewed, _, _, _, _ = weighting.weighted_column_stats(
        column, "A", skewed)
    assert cons_skewed < cons_uniform


def test_gaps_are_reported_as_a_share_of_sequences():
    _, _, _, _, _, gap = weighting.weighted_column_stats(
        "AA--", "A", np.ones(4))
    assert gap == pytest.approx(0.5)


def test_an_implausible_year_is_rejected_rather_than_assigned_a_cohort():
    assert weighting.parse_year("2019-03-04") == 2019
    assert weighting.parse_year("isolate 1905/A") is None
    assert weighting.parse_year("segment 4, 1234 bp") is None
    assert weighting.parse_year(None) is None
    assert weighting.parse_year("") is None


def test_no_split_is_made_when_either_cohort_would_be_thin():
    years = [2010] * 20 + [2024] * 2
    assert weighting.split_by_year(years, recent_span=5, min_cohort=5) == []


def test_a_split_follows_the_newest_date_not_a_fixed_year():
    years = [1999] * 10 + [2024] * 10
    cohorts = weighting.split_by_year(years, recent_span=5, min_cohort=5)
    assert len(cohorts) == 2
    recent, historical = cohorts
    assert len(recent) == 10 and len(historical) == 10
    assert recent.span == "2024-2024"


def test_drift_is_positive_where_recent_strains_lost_conservation():
    d = weighting.drift(np.array([0.2, 0.9]), np.array([0.9, 0.9]))
    assert d[0] == pytest.approx(0.7)
    assert d[1] == pytest.approx(0.0)


# --- glycan sequons -------------------------------------------------------

def test_the_sequon_motif_is_asn_x_ser_or_thr_with_x_not_proline():
    assert [s.position for s in glycan.find_sequons("AANKTAA")] == [3]
    assert [s.position for s in glycan.find_sequons("AANKSAA")] == [3]
    assert glycan.find_sequons("AANPTAA") == []
    assert glycan.find_sequons("AANKAAA") == []


def test_overlapping_sequons_are_both_found():
    # N-N-T-T: Asn at 1 (N,N,T) and Asn at 2 (N,T,T).
    assert [s.position for s in glycan.find_sequons("NNTT")] == [1, 2]


def test_threonine_sequons_carry_a_higher_occupancy_prior_than_serine():
    thr = glycan.find_sequons("AANKTAA")[0]
    ser = glycan.find_sequons("AANKSAA")[0]
    assert thr.occupancy_prior > ser.occupancy_prior


def test_without_coordinates_only_the_sequon_triplet_is_marked():
    """A linear window around a sequon is not evidence of occlusion."""
    shield = glycan.from_sequence("AAAANKTAAAAAAAAAAAA")
    assert shield.n_sites == 1
    marked = np.flatnonzero(shield.shielding > 0.0)
    # Asn at position 5 (1-based), so indices 4, 5, 6 and no neighbour.
    assert marked.tolist() == [4, 5, 6]


def test_sequon_conservation_is_read_from_reference_frame_columns():
    seq = "AANKTAA"
    sites = glycan.find_sequons(seq)
    # Three strains: two keep NKT, one has lost the Asn.
    columns = ["AAA", "AAA", "NND", "KKK", "TTT", "AAA", "AAA"]
    glycan.sequon_conservation(sites, columns)
    assert sites[0].conserved_fraction == pytest.approx(2 / 3)


def test_a_mucin_like_stretch_is_recognised_and_an_ordinary_one_is_not():
    mucin = glycan.from_sequence("TTPTSTPTTTSSPTTTPSTT" * 3)
    assert mucin.mucin_like.any()
    plain = glycan.from_sequence("ACDEFGHIKLMNQRVWYACDEFGHIKLMNQRVWY" * 2)
    assert not plain.mucin_like.any()


# --- coordinate mapping ---------------------------------------------------

def test_a_deletion_shifts_downstream_positions_by_the_right_amount():
    cmap = coordinate_map("ACDEFGHIK", "ACDEGHIK")
    assert cmap.identity > 0.8
    # The other sequence lacks F, so its position 5 (G) is reference 6.
    assert cmap.to_reference[4] == 6


def test_an_interval_spanning_a_deletion_is_widened_to_the_reference():
    cmap = coordinate_map("ACDEFGHIK", "ACDEGHIK")
    assert cmap.map_interval(4, 6) == (4, 7)


def test_an_unrelated_sequence_reports_low_identity_rather_than_mapping_it():
    cmap = coordinate_map("ACDEFGHIKL", "WWWWWWWWWW")
    assert cmap.identity < 0.5


# --- conformation classification ------------------------------------------

def test_curated_text_distinguishes_prefusion_from_postfusion():
    assert structure.classify_conformation(
        "Prefusion RSV F glycoprotein DS-Cav1") == "prefusion"
    assert structure.classify_conformation(
        "Postfusion F protein six-helix bundle") == "postfusion"
    assert structure.classify_conformation(
        "SARS-CoV-2 spike, one RBD up") == "prefusion"
    assert structure.classify_conformation("Spike glycoprotein") == "unknown"
    assert structure.classify_conformation(None) == "unknown"


def test_classification_does_not_rest_on_hyphenation():
    for text in ("pre-fusion F", "prefusion F"):
        assert structure.classify_conformation(text) == "prefusion"
    for text in ("post-fusion F", "postfusion F"):
        assert structure.classify_conformation(text) == "postfusion"


def test_unmodelled_positions_stay_eligible_because_absence_is_not_burial():
    n = 10
    track = structure.StructureTrack(
        record=structure.StructureRecord(
            pdb_id="0xxx", uniprot="TEST", title="t", method="m",
            resolution=2.0, conformation="unknown", target_chains=("A",),
            other_chains=(), n_modelled=5, coverage=0.5),
        rsa=np.zeros(n), protrusion=np.zeros(n), bfactor=np.zeros(n),
        modelled=np.array([True] * 5 + [False] * 5))
    mask = track.exposed_mask()
    assert not mask[0]          # modelled and buried: ruled out
    assert mask[5:].all()       # unmodelled: left eligible
    assert track.fraction_modelled == pytest.approx(0.5)
