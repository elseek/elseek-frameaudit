# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Scales, substitution matrix and alignment. All offline."""

from __future__ import annotations

import random

import pytest

from episieve import conservation, scales
from episieve.acquire import _cache_path, acquire_antigen, harvest_tag
from episieve.align import (
    _BL_INDEX, _BL_MATRIX, _SCORE_TABLE, Alignment, _encode, align,
    needleman_wunsch,
)
from episieve.catalog import VIRUSES, Antigen, Virus, entrez_term
from episieve.seqio import SeqRecord, dedupe, parse_fasta, write_fasta


# --- scales ---------------------------------------------------------------

@pytest.mark.parametrize("name,scale", sorted(scales.SCALES.items()))
def test_scale_covers_all_standard_residues(name, scale):
    assert set(scale) == set(scales.AMINO_ACIDS), name


def test_residue_value_falls_back_to_scale_mean():
    scale = scales.PARKER_HYDROPHILICITY
    assert scales.residue_value(scale, "D") == 10.0
    # Non-standard codes must not bias a window up or down.
    assert scales.residue_value(scale, "X") == pytest.approx(scales.scale_mean(scale))
    assert scales.residue_value(scale, "-") == pytest.approx(scales.scale_mean(scale))


def test_known_scale_values():
    # Spot values straight from the source publications.
    assert scales.PARKER_HYDROPHILICITY["W"] == -10.0
    assert scales.KOLASKAR_TONGAONKAR_ANTIGENICITY["C"] == 1.412
    assert scales.EMINI_SURFACE_PROB["K"] == 0.97
    assert scales.KYTE_DOOLITTLE_HYDROPATHY["I"] == 4.5


# --- BLOSUM62 -------------------------------------------------------------

def test_blosum62_is_symmetric():
    assert (_BL_MATRIX == _BL_MATRIX.T).all()


@pytest.mark.parametrize("pair,expected", [
    (("W", "W"), 11), (("C", "C"), 9), (("A", "A"), 4),
    (("D", "E"), 2), (("I", "V"), 3), (("F", "Y"), 3), (("W", "C"), -2),
])
def test_blosum62_spot_values(pair, expected):
    a, b = pair
    assert int(_BL_MATRIX[_BL_INDEX[a], _BL_INDEX[b]]) == expected


def test_unknown_residues_score_uniformly():
    assert int(_SCORE_TABLE[_encode("X")[0], _encode("A")[0]]) == -4


# --- Needleman-Wunsch -----------------------------------------------------

def _alignment_score(ga: str, gb: str, gap_open: int = -11, gap_extend: int = -1) -> int:
    score, in_a, in_b = 0, False, False
    for ca, cb in zip(ga, gb):
        if ca == "-":
            score += gap_extend if in_a else gap_open
            in_a, in_b = True, False
        elif cb == "-":
            score += gap_extend if in_b else gap_open
            in_a, in_b = False, True
        else:
            score += int(_SCORE_TABLE[_encode(ca)[0], _encode(cb)[0]])
            in_a = in_b = False
    return score


def _naive_nw(a: str, b: str, go: int = -11, ge: int = -1) -> int:
    """Textbook Gotoh, used only to check the vectorised implementation."""
    n, m = len(a), len(b)
    enc_a, enc_b = _encode(a), _encode(b)
    NEG = -10 ** 6
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]
    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = go + (i - 1) * ge
    for j in range(1, m + 1):
        Y[0][j] = go + (j - 1) * ge
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            M[i][j] = max(M[i-1][j-1], X[i-1][j-1], Y[i-1][j-1]) + int(_SCORE_TABLE[enc_a[i-1], enc_b[j-1]])
            X[i][j] = max(M[i-1][j] + go, X[i-1][j] + ge)
            Y[i][j] = max(M[i][j-1] + go, Y[i][j-1] + ge)
    return max(M[n][m], X[n][m], Y[n][m])


def test_nw_identical_sequences_have_no_gaps():
    a, b = needleman_wunsch("ACDEFGHIK", "ACDEFGHIK")
    assert a == b == "ACDEFGHIK"


def test_nw_places_a_single_deletion_as_one_gap():
    a, b = needleman_wunsch("ACDEFGHIK", "ACDEGHIK")
    assert a == "ACDEFGHIK"
    assert b.count("-") == 1
    assert b.replace("-", "") == "ACDEGHIK"


def test_nw_affine_penalty_prefers_one_long_gap():
    _, b = needleman_wunsch("ACDEFGHIKLMNPQ", "ACDEPQ")
    # A single contiguous run, not several scattered ones.
    assert b.count("-") == 8
    assert "-" * 8 in b


def test_vectorised_nw_matches_naive_optimum():
    random.seed(11)
    aa = scales.AMINO_ACIDS
    for _ in range(25):
        a = "".join(random.choice(aa) for _ in range(random.randint(5, 40)))
        b = "".join(random.choice(aa) for _ in range(random.randint(5, 40)))
        got = _alignment_score(*needleman_wunsch(a, b))
        assert got == _naive_nw(a, b)


# --- alignment driver -----------------------------------------------------

def test_pairwise_projection_keeps_reference_frame():
    ref = SeqRecord("ref", "MKTAYIAKQRQISFVKSHFSRQ")
    deletion = SeqRecord("del", "MKTAYIAKQRQISFVKSHFSR")       # C-terminal loss
    insertion = SeqRecord("ins", "MKTAYIAKQRQWWISFVKSHFSRQ")    # 2 aa insertion
    aln = align([ref, deletion, insertion], "ref", method="pairwise")

    assert aln.width == len(ref.seq)
    assert all(len(r.seq) == len(ref.seq) for r in aln.records)
    # The insertion is dropped rather than shifting the reference numbering.
    assert aln.records[2].seq.replace("-", "").startswith("MKTAYIAKQRQ")
    assert aln.records[1].seq.endswith("-")


def test_single_sequence_alignment_is_trivial():
    rec = SeqRecord("solo", "ACDEFGHIK")
    aln = align([rec], "solo")
    assert aln.depth == 1 and aln.width == 9


# --- FASTA IO -------------------------------------------------------------

def test_parse_upper_cases_residues():
    # Lower case marks a soft-masked region and names the same residue. Left as
    # it is, every table in the package would read it as an unknown code.
    records = parse_fasta(">a\nmktayiAKQRQ\n")
    assert records[0].seq == "MKTAYIAKQRQ"
    assert scales.residue_value(scales.PARKER_HYDROPHILICITY, records[0].seq[0]) \
        != pytest.approx(scales.scale_mean(scales.PARKER_HYDROPHILICITY))


def test_a_lower_case_alignment_gives_the_same_conservation():
    upper = conservation.analyse(_alignment_from(">ref\nACDE\n>s1\nACDQ\n"))
    lower = conservation.analyse(_alignment_from(">ref\nacde\n>s1\nacdq\n"))
    assert list(upper.conservation) == list(lower.conservation)
    assert upper.reference_seq == lower.reference_seq == "ACDE"


def _alignment_from(text):
    return Alignment(parse_fasta(text), "test", "ref")


def test_parse_and_dedupe_fasta():
    text = ">a desc one\nACDE\nFGHI\n>b\nACDEFGHI\n>c\nKLMN\n"
    records = parse_fasta(text)
    assert [r.id for r in records] == ["a", "b", "c"]
    assert records[0].seq == "ACDEFGHI"
    assert records[0].description == "desc one"
    kept = dedupe(records)
    assert [r.id for r in kept] == ["a", "c"]


# --- the reference frame --------------------------------------------------

def test_align_refuses_to_substitute_another_record_for_the_reference():
    records = [SeqRecord("other", "ACDEFGHIK"), SeqRecord("second", "ACDEFGHIK")]
    with pytest.raises(ValueError, match="YP_173238.1"):
        align(records, "YP_173238.1", method="pairwise")


def test_a_single_record_still_has_to_be_the_reference():
    with pytest.raises(ValueError, match="wanted"):
        align([SeqRecord("other", "ACDEFGHIK")], "wanted")


def test_alignment_reference_has_to_be_in_the_alignment():
    aln = Alignment([SeqRecord("other", "ACDE")], "test", "wanted")
    with pytest.raises(ValueError, match="wanted"):
        aln.reference()


def _cache_antigen(cache_dir, virus, antigen, ref, homologues):
    """Write the two cache files acquire_antigen reads, so it needs no network.

    The paths come from the module itself; spelling them out here would make
    this test pass against a stale cache the moment the key changes.
    """
    write_fasta([ref], _cache_path(cache_dir, virus, antigen, "ref"))
    write_fasta(homologues, _cache_path(cache_dir, virus, antigen, "homologues",
                                        harvest_tag("ncbi", 400, 0.25)))


def _one_antigen():
    antigen = Antigen("S", "Spike glycoprotein", "YP_000001.1", "surface")
    virus = Virus("testvirus", "Test virus", "Test virus", 1, "Testviridae", [antigen])
    return virus, antigen


def test_the_search_itself_carries_the_length_window():
    # Gating only the records that come back lets a quota fill with fragments.
    virus = VIRUSES["hmpv"]
    term = entrez_term(virus, virus.antigen("F"), False, min_len=404, max_len=673)
    assert "404:673[SLEN]" in term
    assert '"human metapneumovirus"[Organism]' in term
    assert '"fusion protein"[Protein Name]' in term


def test_every_catalogue_antigen_has_something_to_search_for():
    # With no synonyms the query reduces to "AND ()", which Entrez rejects.
    for virus in VIRUSES.values():
        for antigen in virus.antigens:
            assert antigen.search_terms, f"{virus.key}/{antigen.gene}"


def test_the_length_window_is_omitted_when_it_is_not_known():
    virus, antigen = _one_antigen()
    assert "[SLEN]" not in entrez_term(virus, antigen, False)
    assert "[SLEN]" not in entrez_term(virus, antigen, False, min_len=404)
    assert "[SLEN]" not in entrez_term(virus, antigen, False, max_len=673)


def test_the_harvest_tag_records_the_settings_that_change_what_is_fetched():
    tag = harvest_tag("ncbi", 400, 0.25)
    assert tag == "ncbi-n400-t25-slen"
    assert harvest_tag("uniprot", 50, 0.1, True) == "uniprot-n50-t10-slen-refseq"


def test_acquisition_keeps_the_reference_accession_when_its_sequence_is_duplicated(tmp_path):
    # The case that was silently wrong: the harvest already holds the reference
    # molecule, under a second accession, and another record comes first.
    virus, antigen = _one_antigen()
    ref = SeqRecord("YP_000001.1", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ")
    duplicate = SeqRecord("AAA11111.1", ref.seq)
    other = SeqRecord("AAA22222.1", "MKTAYIAKQRQISFVKSHFSRQLEERLG")
    _cache_antigen(tmp_path, virus, antigen, ref, [other, duplicate])

    seqs = acquire_antigen(virus, antigen, cache_dir=tmp_path)

    assert seqs.reference.id == "YP_000001.1"
    assert "YP_000001.1" in {h.id for h in seqs.homologues}
    # The duplicate gave way rather than being added to, so the depth that the
    # conservation statistics are computed over does not change.
    assert seqs.n_homologues == 2
    assert "AAA11111.1" not in {h.id for h in seqs.homologues}


def test_acquired_sequences_put_conservation_in_the_catalogued_frame(tmp_path):
    # End to end: a profiled position must mean a position of the accession the
    # catalogue names, not of whichever record the harvest returned first.
    virus, antigen = _one_antigen()
    ref = SeqRecord("YP_000001.1", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ")
    shorter = SeqRecord("AAA22222.1", ref.seq[:-5])
    _cache_antigen(tmp_path, virus, antigen, ref, [shorter, SeqRecord("AAA11111.1", ref.seq)])

    seqs = acquire_antigen(virus, antigen, cache_dir=tmp_path)
    aln = align(seqs.homologues, seqs.reference.id, method="pairwise")
    track = conservation.analyse(aln)

    assert track.reference_id == "YP_000001.1"
    assert track.reference_seq == ref.seq
    assert len(track.conservation) == len(ref.seq)
