# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Conservation, B-cell propensity, topology and scoring. All offline."""

from __future__ import annotations

import numpy as np
import pytest

from episieve import bcell, conservation, score, topology
from episieve.align import Alignment
from episieve.catalog import Antigen, Virus, resolve_viruses, VIRUSES
from episieve.scales import EMINI_MEAN_SURFACE_PROB, EMINI_SURFACE_PROB
from episieve.seqio import SeqRecord

# A realistic membrane-spanning helix. Real anchors are 21-25 residues; a
# 19-residue block is too short to survive a 19-residue averaging window.
TM_HELIX = "LLVLLAVLFALLFLVLLWMGVLGIA"


def _alignment(seqs, ref_id="ref"):
    records = [SeqRecord(f"s{i}" if i else ref_id, s) for i, s in enumerate(seqs)]
    return Alignment(records, "test", ref_id)


# --- conservation ---------------------------------------------------------

def test_invariant_column_is_fully_conserved():
    track = conservation.analyse(_alignment(["ACDE"] * 6))
    assert track.conservation == pytest.approx(1.0)
    assert track.entropy == pytest.approx(0.0)
    assert track.identity == pytest.approx(1.0)


def test_variable_column_lowers_conservation():
    # Position 2 varies across four sequences, the rest are fixed.
    track = conservation.analyse(_alignment(["AADE", "ACDE", "AEDE", "AFDE"]))
    assert track.conservation[0] == pytest.approx(1.0)
    assert track.conservation[1] < 0.1          # 4 distinct residues in 4 sequences
    assert track.entropy[1] == pytest.approx(2.0)   # log2(4)
    assert track.consensus[0] == "A"


def test_gaps_are_reported_and_excluded_from_entropy():
    track = conservation.analyse(_alignment(["ACDE", "ACD-", "ACD-"]))
    assert track.gap_frac[3] == pytest.approx(2 / 3)
    assert track.conservation[3] == pytest.approx(1.0)  # the one observation is invariant


def test_entropy_normalisation_accounts_for_shallow_sets():
    # Two sequences differing at one site: maximum achievable entropy is 1 bit,
    # so conservation there must be 0, not 1 - 1/log2(20).
    track = conservation.analyse(_alignment(["AC", "AD"]))
    assert track.conservation[1] == pytest.approx(0.0)


def test_reference_coordinates_skip_reference_gaps():
    aln = Alignment(
        [SeqRecord("ref", "AC-DE"), SeqRecord("s1", "ACXDE")], "test", "ref"
    )
    track = conservation.analyse(aln)
    assert track.reference_seq == "ACDE"
    assert len(track.conservation) == 4


# --- B-cell propensity ----------------------------------------------------

def test_emini_matches_the_published_formula():
    profile = bcell.emini_surface_probability("KKKKKK", window=6)
    expected = (EMINI_SURFACE_PROB["K"] / EMINI_MEAN_SURFACE_PROB) ** 6
    assert profile[2] == pytest.approx(expected, rel=1e-9)


def test_parker_window_mean_is_exact_for_a_homopolymer():
    profiles = bcell.profile("DDDDDDDDD")
    assert profiles.profiles["parker"][4] == pytest.approx(10.0)


def test_combined_profile_is_standardised():
    profiles = bcell.profile("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEK")
    assert np.median(profiles.combined) == pytest.approx(0.0, abs=1e-9)


def test_region_calling_respects_length_bounds():
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKDDDDDDKKKKKKNNNNNN"
    profiles = bcell.profile(seq)
    regions = bcell.call_regions(profiles, percentile=60, min_length=8, max_length=14)
    assert regions
    assert all(8 <= r.length <= 14 for r in regions)
    assert all(r.peptide == seq[r.start - 1 : r.end] for r in regions)
    assert all(r.source == "propensity" for r in regions)


def test_eligible_mask_confines_calls_and_threshold():
    # Strongly hydrophilic tail that would otherwise dominate the percentile.
    seq = "A" * 30 + "D" * 30
    profiles = bcell.profile(seq)
    eligible = np.zeros(len(seq), dtype=bool)
    eligible[:30] = True
    regions = bcell.call_regions(profiles, percentile=75, min_length=8,
                                 max_length=25, eligible=eligible)
    assert regions, "calibrating on the eligible window should still yield calls"
    assert all(r.end <= 30 for r in regions)


def test_percentile_is_relaxed_when_it_cannot_admit_min_length():
    seq = "MKTAYIAKQRQISFVKSHFSRQ"            # 22 residues
    profiles = bcell.profile(seq)
    eligible = np.ones(len(seq), dtype=bool)
    # 75th percentile of 22 values admits ~6 residues; min_length 8 needs more.
    strict = float(np.percentile(profiles.combined, 75))
    regions = bcell.call_regions(profiles, percentile=75, min_length=8,
                                 max_length=20, eligible=eligible)
    relaxed = min((profiles.combined[r.start - 1 : r.end].min() for r in regions),
                  default=strict)
    assert relaxed <= strict


def test_whole_stretch_fallback_is_labelled():
    seq = "MSLLTEVETPIRNEWGCRCNGSS"
    profiles = bcell.profile(seq)
    eligible = np.zeros(len(seq), dtype=bool)
    eligible[:22] = True
    regions = bcell.call_whole_stretches(profiles, eligible, min_length=8, max_length=25)
    assert len(regions) == 1
    assert regions[0].source == "whole-ectodomain"
    assert (regions[0].start, regions[0].end) == (1, 22)


# --- topology -------------------------------------------------------------

def test_soluble_protein_is_fully_accessible():
    seq = "MSDNGPQNQRNAPRITFGGPSDSTGSNQNGERSGARSKQRRPQGLPNNTASWFTALTQHGKEDLKFPRGQ"
    top = topology.predict(seq)
    assert top.accessible_mask().all()
    assert top.tm_segments == []


def test_membrane_anchor_marks_a_cytoplasmic_tail():
    seq = "D" * 200 + TM_HELIX + "KKRRQQEEDD"
    top = topology.predict(seq)
    assert top.tm_segments, "a C-terminal hydrophobic helix should be an anchor"
    assert top.cytoplasmic is not None
    mask = top.accessible_mask()
    assert mask[:200].all()
    assert not mask[-10:].any()


def test_internal_hydrophobic_patch_is_not_read_as_an_anchor():
    # An internal fusion-peptide-like stretch must not make everything
    # downstream look cytoplasmic.
    seq = "D" * 60 + TM_HELIX + "D" * 200
    top = topology.predict(seq)
    assert top.tm_segments == []
    assert top.cytoplasmic is None
    assert top.buried_segments


def test_user_supplied_ectodomain_overrides_everything():
    seq = "A" * 100
    top = topology.resolve(seq, ectodomain=(10, 20), allow_network=False)
    mask = top.accessible_mask()
    assert mask[9:20].all()
    assert not mask[:9].any()
    assert top.source == "user-specified ectodomain"


def test_zone_of_reports_the_dominant_zone():
    seq = "D" * 200 + TM_HELIX + "KKRRQQEEDD"
    top = topology.predict(seq)
    assert top.zone_of(1, 50) == "ectodomain"
    assert top.zone_of(len(seq) - 5, len(seq)) == "cytoplasmic"


# --- scoring --------------------------------------------------------------

def _region(start=1, end=10, combined=1.0, conservation_=0.9, hydropathy=-1.0):
    return bcell.EpitopeRegion(
        start=start, end=end, peptide="A" * (end - start + 1), combined=combined,
        scores={k: 1.0 for k in bcell.DEFAULT_WINDOWS},
        conservation=conservation_, identity=conservation_, hydropathy=hydropathy,
        n_methods_supporting=4,
    )


def _fixture(seq_len=40):
    virus = Virus("v", "Test virus", "Test organism", 1, "Testviridae", [])
    antigen = Antigen("X", "Test antigen", "REF_1", "surface")
    seq = "D" * seq_len
    profiles = bcell.profile(seq)
    track = conservation.analyse(_alignment([seq, seq]))
    top = topology.predict(seq, ectodomain=(1, seq_len))
    return virus, antigen, profiles, track, top


def test_geometric_mean_punishes_a_weak_component():
    virus, antigen, profiles, track, top = _fixture()
    strong = score.score_epitopes(virus, antigen, [_region(conservation_=0.95)],
                                  profiles, track, top)
    weak = score.score_epitopes(virus, antigen, [_region(conservation_=0.02)],
                                profiles, track, top)
    assert strong[0].composite > weak[0].composite
    # A near-zero on one axis must not be averaged away by the others.
    assert weak[0].composite < 0.35 * strong[0].composite


def test_hydrophobic_regions_are_penalised():
    virus, antigen, profiles, track, top = _fixture()
    polar = score.score_epitopes(virus, antigen, [_region(hydropathy=-1.0)],
                                 profiles, track, top)[0]
    greasy = score.score_epitopes(virus, antigen, [_region(hydropathy=2.5)],
                                  profiles, track, top)[0]
    assert greasy.hydropathy_penalty < polar.hydropathy_penalty
    assert greasy.composite < polar.composite


def test_inaccessible_regions_are_dropped():
    virus, antigen, profiles, track, _ = _fixture()
    blocked = topology.predict("D" * 40, ectodomain=(30, 40))
    kept = score.score_epitopes(virus, antigen, [_region(1, 10)], profiles,
                                track, blocked, require_accessible=True)
    assert kept == []
    reported = score.score_epitopes(virus, antigen, [_region(1, 10)], profiles,
                                    track, blocked, require_accessible=False)
    assert len(reported) == 1


def test_epitopes_are_returned_in_rank_order():
    virus, antigen, profiles, track, top = _fixture()
    regions = [_region(1, 10, conservation_=0.5), _region(11, 20, conservation_=0.99)]
    scored = score.score_epitopes(virus, antigen, regions, profiles, track, top)
    assert [e.start for e in scored] == [11, 1]


# --- catalogue ------------------------------------------------------------

def test_panels_resolve_without_duplicates():
    viruses = resolve_viruses(["core", "sars2", "influenza"])
    keys = [v.key for v in viruses]
    assert len(keys) == len(set(keys))
    assert "sars2" in keys and "flua" in keys


def test_unknown_virus_is_rejected():
    with pytest.raises(KeyError):
        resolve_viruses(["not_a_virus"])


def test_every_catalogue_antigen_is_well_formed():
    for key, virus in VIRUSES.items():
        assert virus.antigens, key
        for ag in virus.antigens:
            assert ag.reference and ag.reference[0].isalpha(), (key, ag.gene)
            assert ag.role in {"surface", "internal", "accessory"}, (key, ag.gene)
            assert ag.search_terms, (key, ag.gene)


def test_accessibility_component_discriminates():
    """Guard against a saturated accessibility term.

    Emini surface probability is a product over the window divided by 0.37**n,
    so a hydrophilic hexapeptide scores in the tens or hundreds. Dividing by
    the published decision threshold of 1.0 and capping pinned every candidate
    at exactly 1.0, which silently removed the component from the ranking.
    """
    seq = ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKAL"
           "PDAGDKRLLVLLAVLFALLFLVLLWMGVLGIADDDKKKNNNRRRSSSTTTEEEQQQGGGPPP")
    profiles = bcell.profile(seq)
    top = topology.predict(seq, ectodomain=(1, len(seq)))
    track = conservation.analyse(_alignment([seq, seq]))
    virus = Virus("v", "Test virus", "Test organism", 1, "Testviridae", [])
    antigen = Antigen("X", "Test antigen", "REF_1", "surface")

    regions = bcell.call_regions(profiles, percentile=50, min_length=8, max_length=20,
                                 conservation=track.conservation,
                                 identity=track.identity)
    scored = score.score_epitopes(virus, antigen, regions, profiles, track, top)
    assert len(scored) >= 3

    values = {round(e.components["accessibility"], 4) for e in scored}
    assert len(values) > 1, "accessibility must vary between candidates"
    assert all(0.0 < v < 1.0 for v in values), "component must stay strictly inside (0, 1)"


def test_robust_z_survives_a_degenerate_profile():
    # A constant profile has zero spread; a near-constant one has almost none.
    assert np.allclose(bcell._robust_z(np.full(10, 3.0)), 0.0)
    z = bcell._robust_z(np.array([1.0] * 19 + [1.0 + 1e-9]))
    assert np.isfinite(z).all()
    assert np.abs(z).max() <= bcell._Z_CLIP
