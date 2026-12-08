# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Self-similarity, developability and population coverage. All offline."""

from __future__ import annotations

import numpy as np
import pytest

from episieve import developability as dv, population as pc, selfsim as ss


# --- the proteome index ---------------------------------------------------

FASTA = (">sp|P00001|AAA_HUMAN Alpha OS=Homo sapiens GN=AAA\n"
         "MKTIIALSYIFCLVFA\n"
         ">sp|P00002|BBB_HUMAN Beta OS=Homo sapiens GN=BBB\n"
         "QKLPGNDNSTATLCLGHH\n"
         ">sp|P00003|CCC_HUMAN Gamma OS=Homo sapiens\n"
         "WWWWYYYY\n")


@pytest.fixture(scope="module")
def mini():
    return ss.parse_proteome(FASTA, "mini")


def test_the_index_recovers_accession_and_gene(mini):
    assert mini.n_proteins == 3
    assert mini.n_residues == 16 + 18 + 8
    assert mini.label(0) == "AAA (P00001)"
    assert mini.label(2) == "P00003"       # no GN= in the header


def test_an_offset_maps_back_to_its_protein(mini):
    for i, acc in enumerate(("P00001", "P00002", "P00003")):
        assert mini.accessions[mini.locate(mini.starts[i])] == acc
        end = mini.starts[i] + (16, 18, 8)[i] - 1
        assert mini.accessions[mini.locate(end)] == acc


def test_no_match_can_straddle_two_proteins(mini):
    """The junction of protein 1 and 2 must not read as a sequence."""
    junction = "VFAQKL"
    assert mini.text.find(junction) < 0
    assert ss.longest_exact(junction, mini, floor=6).length < 6


# --- exact identity -------------------------------------------------------

def test_the_longest_identical_stretch_is_found_not_approximated(mini):
    # Thirteen residues of protein 2 with one substitution in the middle, so
    # the longest identical run lies on one side of it: QKLPG is 5 residues
    # and DNSTATL is 7, and the answer must be the longer one.
    hit = ss.longest_exact("QKLPGWDNSTATL", mini, floor=4)
    assert hit.length == 7
    assert hit.fragment == "DNSTATL"
    assert hit.start == 6
    assert hit.proteins == ("BBB (P00002)",)


def test_a_peptide_present_whole_is_reported_whole(mini):
    hit = ss.longest_exact("MKTIIALSYIFCLVFA", mini, floor=6)
    assert hit.length == 16 and hit.found
    assert hit.proteins == ("AAA (P00001)",)


def test_a_peptide_absent_from_the_proteome_scores_zero(mini):
    hit = ss.longest_exact("HHHHHHHHHH", mini, floor=6)
    assert hit.length == 0 and not hit.found
    assert "no identical stretch" in hit.summary()


def test_a_peptide_shorter_than_the_floor_is_not_scored(mini):
    assert ss.longest_exact("MKT", mini, floor=6).length == 0


def test_every_protein_carrying_the_longest_stretch_is_named():
    text = (">sp|P1|A_HUMAN x GN=A\nAAAWWWCCC\n"
            ">sp|P2|B_HUMAN x GN=B\nGGGWWWTTT\n")
    prot = ss.parse_proteome(text, "two")
    hit = ss.longest_exact("WWW", prot, floor=3)
    assert hit.length == 3
    assert set(hit.proteins) == {"A (P1)", "B (P2)"}


def test_the_shuffle_null_cannot_be_beaten_by_composition_alone(mini):
    """A peptide that is one residue repeated has no order to destroy."""
    mean, p = ss.chance_length("WWWWWWWW", mini, trials=5, floor=4)
    assert p == pytest.approx(1.0)
    assert mean == pytest.approx(ss.longest_exact("WWWWWWWW", mini,
                                                  floor=4).length)


def test_a_genuine_copy_beats_its_own_shuffles(mini):
    mean, p = ss.chance_length("QKLPGNDNSTATLCLGHH", mini, trials=10, floor=5)
    assert p == pytest.approx(0.0)
    assert mean < 18


def test_longer_k_mers_match_a_proteome_less_often(mini):
    rates = [ss.random_match_rate(mini, k, trials=200) for k in (3, 4, 5)]
    assert rates[0] >= rates[1] >= rates[2]


def test_the_local_alignment_is_reported_as_seeded(mini):
    lm = ss.best_local("MKTIIALSYIFCLVFA", mini, floor=6)
    assert lm.identity == pytest.approx(1.0)
    assert lm.protein == "AAA (P00001)"
    assert lm.seeded is True


def test_a_peptide_with_no_seed_gets_no_local_alignment(mini):
    assert ss.best_local("HHHHHHHHHH", mini, floor=6).protein == ""


# --- liability motifs -----------------------------------------------------

def test_overlapping_motifs_are_all_reported():
    """NGS carries an NG, an NS and a sequon; reporting one understates it."""
    tags = {x.tag for x in dv.find_liabilities("AANGSAA")}
    assert {"DeAmdH", "Ngly"} <= tags


def test_consecutive_sites_are_not_swallowed_by_the_first():
    hits = [x for x in dv.find_liabilities("NGNGNG") if x.tag == "DeAmdH"]
    assert [x.offset for x in hits] == [0, 2, 4]


def test_severity_tiers_follow_the_published_table():
    assert dv.find_liabilities("ANGA")[0].severity == "high"
    # NG is high and the NA that follows it is medium.
    assert {x.severity for x in dv.find_liabilities("ANGNA")} == {"high", "medium"}
    # NN and NA are both medium; neither is high.
    assert {x.severity for x in dv.find_liabilities("ANNA")} == {"medium"}
    # SN alone, with nothing after the Asn that any other motif matches.
    assert [x.severity for x in dv.find_liabilities("GSNC")] == ["low"]


def test_positions_are_reported_in_reference_numbering():
    hit = dv.find_liabilities("AANGAA", start=101)[0]
    assert hit.position == 103 and hit.match == "NG"


def test_an_integrin_motif_is_flagged_at_low_severity():
    hits = [x for x in dv.find_liabilities("AARGDAA") if x.tag == "IntBind"]
    assert len(hits) == 1 and hits[0].severity == "low"


# --- cysteine pairing -----------------------------------------------------

def test_a_cysteine_whose_partner_is_outside_the_peptide_is_flagged():
    prof = dv.profile_peptide("ACDEF", 10, 14,
                              ss_pairs={frozenset((11, 200))})
    assert [c.state for c in prof.cysteines] == ["paired"]
    assert len(prof.unpaired_in_peptide) == 1
    assert "native partner" in " ".join(prof.notes())


def test_a_pair_wholly_inside_the_peptide_is_not_flagged():
    prof = dv.profile_peptide("ACDEC", 10, 14,
                              ss_pairs={frozenset((11, 14))})
    assert prof.unpaired_in_peptide == []


def test_a_cysteine_free_in_the_native_fold_is_flagged():
    prof = dv.profile_peptide("ACDEF", 10, 14, ss_pairs=set())
    assert [c.state for c in prof.cysteines] == ["free"]
    assert len(prof.unpaired_in_peptide) == 1


def test_an_unmodelled_cysteine_is_not_called_free():
    modelled = np.ones(20, dtype=bool)
    modelled[10] = False                    # position 11
    prof = dv.profile_peptide("ACDEF", 10, 14, ss_pairs=set(),
                              modelled=modelled)
    assert [c.state for c in prof.cysteines] == ["unmodelled"]
    assert prof.unpaired_in_peptide == []


def test_without_coordinates_pairing_is_unknown_not_assumed_free():
    prof = dv.profile_peptide("ACDEF", 10, 14)
    assert [c.state for c in prof.cysteines] == ["unmodelled"]
    assert prof.unpaired_in_peptide == []


# --- physical properties and enrichment -----------------------------------

def test_charge_and_hydropathy_have_the_expected_sign():
    basic = dv.profile_peptide("KKKKRRRR", 1, 8)
    acidic = dv.profile_peptide("DDDDEEEE", 1, 8)
    assert basic.net_charge > 3 and acidic.net_charge < -3
    assert basic.isoelectric_point > 10 and acidic.isoelectric_point < 5
    assert dv.profile_peptide("LLLLIIII", 1, 8).gravy > 2


def test_a_peptide_with_no_net_charge_at_working_pH_is_flagged():
    prof = dv.profile_peptide("AAAHAAA", 1, 7)
    assert prof.near_isoelectric == (abs(prof.isoelectric_point
                                         - dv.WORKING_PH) <= dv.PI_MARGIN)


def test_the_longest_hydrophobic_run_is_measured():
    prof = dv.profile_peptide("KLLLLLLLK", 1, 9)
    assert prof.longest_hydrophobic_run == 7
    assert any("consecutive hydrophobic" in n for n in prof.notes())


def test_enrichment_compares_candidates_with_the_whole_antigen():
    antigen = "A" * 100 + "NG"
    screen = dv.screen(antigen, [("NGAAAA", 101, 106)])
    # One high-severity hit in 6 candidate residues against one in 102.
    assert screen.enrichment("high") == pytest.approx(102 / 6, rel=1e-6)


def test_enrichment_is_undefined_rather_than_zero_without_background():
    screen = dv.screen("A" * 50, [("AAAAAA", 1, 6)])
    assert screen.enrichment("high") != screen.enrichment("high")  # NaN


# --- population coverage --------------------------------------------------

def test_the_published_worked_example_is_reproduced():
    """Bui et al. (2006): A1 at 0.1518 and B8 at 0.0941 give 28.06 %,
    17.93 % and about 41 % combined."""
    a = pc.AlleleFrequencies("NAm Caucasian", {"HLA-A*01:01": 0.1518})
    b = pc.AlleleFrequencies("NAm Caucasian", {"HLA-B*08:01": 0.0941})
    both = pc.AlleleFrequencies("NAm Caucasian",
                                {"HLA-A*01:01": 0.1518, "HLA-B*08:01": 0.0941})
    hits = {"HLA-A*01:01": [0], "HLA-B*08:01": [1]}
    assert pc.coverage(hits, a).coverage == pytest.approx(0.2806, abs=5e-5)
    assert pc.coverage(hits, b).coverage == pytest.approx(0.1793, abs=5e-5)
    assert pc.coverage(hits, both).coverage == pytest.approx(0.4096, abs=5e-4)


def test_a_homozygote_presents_one_allele_not_two():
    """Equation 4: a homozygous pair contributes its allele's hits once."""
    f = pc.AlleleFrequencies("fixed", {"HLA-A*02:01": 1.0})
    r = pc.coverage({"HLA-A*02:01": [0, 1, 2]}, f)
    assert r.coverage == pytest.approx(1.0)
    assert r.average_hits == pytest.approx(3.0)


def test_an_incomplete_locus_is_completed_with_an_unidentified_allele():
    """Equation 1: the residual frequency must not be given away for free."""
    f = pc.AlleleFrequencies("half", {"HLA-A*02:01": 0.5})
    r = pc.coverage({"HLA-A*02:01": [0]}, f)
    assert r.coverage == pytest.approx(1 - 0.5 ** 2)


def test_frequencies_summing_above_one_are_scaled_not_rejected():
    f = pc.AlleleFrequencies("over", {"HLA-A*02:01": 1.2, "HLA-A*01:01": 0.8})
    r = pc.coverage({"HLA-A*02:01": [0]}, f)
    assert r.coverage == pytest.approx(1 - 0.4 ** 2)


def test_an_epitope_binding_nothing_in_the_table_covers_nobody():
    f = pc.AlleleFrequencies("x", {"HLA-A*02:01": 1.0})
    r = pc.coverage({"HLA-B*07:02": [0]}, f)
    assert r.coverage == pytest.approx(0.0)
    assert r.n_alleles_unknown == ("HLA-B*07:02",)
    assert "absent from the frequency table" in r.summary()


def test_loci_are_separable_for_the_class_I_class_II_split():
    f = pc.AlleleFrequencies("x", {"HLA-A*02:01": 1.0, "HLA-DRB1*01:01": 1.0})
    hits = {"HLA-A*02:01": [0], "HLA-DRB1*01:01": [1]}
    assert pc.coverage(hits, f, loci=["A"]).loci == ("A",)
    assert pc.coverage(hits, f, loci=["DRB1"]).coverage == pytest.approx(1.0)
    with pytest.raises(pc.CoverageUnavailable):
        pc.coverage(hits, f, loci=["B"])


def test_a_class_II_pair_is_keyed_on_its_beta_locus():
    """Treating the two chains as separate loci would double-count one
    molecule."""
    assert pc.locus_of("HLA-DPA1*01:03/DPB1*02:01") == "DPB1"
    assert pc.locus_of("HLA-A*02:01") == "A"
    assert pc.locus_of("DRB1*15:01") == "DRB1"


def test_pc90_is_below_one_when_coverage_is_below_ninety_percent():
    f = pc.AlleleFrequencies("thin", {"HLA-A*02:01": 0.1})
    r = pc.coverage({"HLA-A*02:01": [0]}, f)
    assert r.coverage < 0.9
    assert r.pc90 < 1.0


def test_the_distribution_is_a_distribution():
    f = pc.AlleleFrequencies("x", {"HLA-A*02:01": 0.3, "HLA-A*01:01": 0.3,
                                   "HLA-B*07:02": 0.4})
    r = pc.coverage({"HLA-A*02:01": [0], "HLA-B*07:02": [1, 2]}, f)
    assert r.distribution.sum() == pytest.approx(1.0)
    assert r.cumulative[0] == pytest.approx(1.0)
    assert r.coverage == pytest.approx(1.0 - r.distribution[0])


def test_a_table_given_in_percent_is_converted(tmp_path):
    path = tmp_path / "freq.tsv"
    path.write_text("allele\tfrequency\tpopulation\n"
                    "HLA-A*02:01\t28.5\tEuropean\n"
                    "HLA-A*01:01\t15.2\tEuropean\n")
    pops = pc.read_frequencies(path)
    assert len(pops) == 1
    assert sum(pops[0].frequencies.values()) == pytest.approx(0.437)


def test_a_table_without_a_population_column_is_one_population(tmp_path):
    path = tmp_path / "freq.csv"
    path.write_text("Allele,Freq\nHLA-A*02:01,0.28\n")
    pops = pc.read_frequencies(path)
    assert len(pops) == 1 and pops[0].population == "all"


def test_a_table_missing_a_required_column_is_refused(tmp_path):
    path = tmp_path / "bad.tsv"
    path.write_text("allele\tcount\nHLA-A*02:01\t12\n")
    with pytest.raises(pc.CoverageUnavailable):
        pc.read_frequencies(path)


def test_the_spread_between_populations_is_reported():
    hits = {"HLA-A*02:01": [0]}
    pops = [pc.AlleleFrequencies("wide", {"HLA-A*02:01": 0.5}),
            pc.AlleleFrequencies("narrow", {"HLA-A*02:01": 0.02})]
    rep = pc.report(hits, pops)
    assert rep.worst.population == "narrow"
    assert "lowest" in rep.summary()
    assert rep.mean > rep.worst.coverage
