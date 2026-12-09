# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Tests for homology-based exposure transfer and for the audited scales.

The scale tests are value-for-value regressions. They exist because two of the
six tables were wrong when they were first entered (three Emini values
transposed, and a flexibility table filed under the wrong paper) and nothing
in the pipeline would have failed because of it. A propensity scale that is
quietly corrupt and one that genuinely does not predict anything look the same
from the output.
"""

import inspect

import numpy as np
import pytest

from episieve import scales, transfer
from episieve.structure import Homology, StructureUnavailable, residue_map


# --------------------------------------------------------------------------
# Scales, checked against AAindex and the IEDB tool documentation.
# --------------------------------------------------------------------------

AAINDEX_PARJ860101 = {
    "A": 2.1, "R": 4.2, "N": 7.0, "D": 10.0, "C": 1.4, "Q": 6.0, "E": 7.8,
    "G": 5.7, "H": 2.1, "I": -8.0, "L": -9.2, "K": 5.7, "M": -4.2, "F": -9.2,
    "P": 2.1, "S": 6.5, "T": 5.2, "W": -10.0, "Y": -1.9, "V": -3.7,
}
AAINDEX_VINM940101 = {
    "A": 0.984, "R": 1.008, "N": 1.048, "D": 1.068, "C": 0.906, "Q": 1.037,
    "E": 1.094, "G": 1.031, "H": 0.950, "I": 0.927, "L": 0.935, "K": 1.102,
    "M": 0.952, "F": 0.915, "P": 1.049, "S": 1.046, "T": 0.997, "W": 0.904,
    "Y": 0.929, "V": 0.931,
}
AAINDEX_KYTJ820101 = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
# IEDB B-cell tool documentation, Emini surface accessibility.
IEDB_EMINI = {
    "A": 0.49, "C": 0.26, "D": 0.81, "E": 0.84, "F": 0.42, "G": 0.48,
    "H": 0.66, "I": 0.34, "K": 0.97, "L": 0.40, "M": 0.48, "N": 0.78,
    "P": 0.75, "Q": 0.84, "R": 0.95, "S": 0.65, "T": 0.70, "V": 0.36,
    "W": 0.51, "Y": 0.76,
}
# IEDB B-cell tool documentation, Kolaskar & Tongaonkar antigenicity.
IEDB_KOLASKAR = {
    "A": 1.064, "C": 1.412, "D": 0.866, "E": 0.851, "F": 1.091, "G": 0.874,
    "H": 1.105, "I": 1.152, "K": 0.930, "L": 1.250, "M": 0.826, "N": 0.776,
    "P": 1.064, "Q": 1.015, "R": 0.873, "S": 1.012, "T": 0.909, "V": 1.383,
    "W": 0.893, "Y": 1.161,
}
# IEDB B-cell tool documentation, Chou & Fasman beta-turn.
IEDB_CHOU_FASMAN = {
    "A": 0.66, "C": 1.19, "D": 1.46, "E": 0.74, "F": 0.60, "G": 1.56,
    "H": 0.95, "I": 0.47, "K": 1.01, "L": 0.59, "M": 0.60, "N": 1.56,
    "P": 1.52, "Q": 0.98, "R": 0.95, "S": 1.43, "T": 0.96, "V": 0.50,
    "W": 0.96, "Y": 1.14,
}


@pytest.mark.parametrize("name,published", [
    ("parker", AAINDEX_PARJ860101),
    ("flexibility", AAINDEX_VINM940101),
    ("kyte_doolittle", AAINDEX_KYTJ820101),
    ("emini", IEDB_EMINI),
    ("kolaskar_tongaonkar", IEDB_KOLASKAR),
    ("chou_fasman_turn", IEDB_CHOU_FASMAN),
])
def test_every_scale_matches_its_published_table(name, published):
    ours = scales.SCALES[name]
    assert set(ours) == set(scales.AMINO_ACIDS)
    for residue, value in published.items():
        assert ours[residue] == pytest.approx(value, abs=1e-9), residue


def test_emini_asparagine_and_aspartate_are_not_transposed():
    """The specific error the audit found: Asn below Asp, not above it.

    Asp is the more exposed of the two in Janin's surface statistics, which the
    Emini scale is taken from, and Glu carries Gln's value rather than Arg's.
    """
    assert scales.EMINI_SURFACE_PROB["N"] == pytest.approx(0.78)
    assert scales.EMINI_SURFACE_PROB["D"] == pytest.approx(0.81)
    assert scales.EMINI_SURFACE_PROB["E"] == pytest.approx(0.84)
    assert scales.EMINI_SURFACE_PROB["N"] < scales.EMINI_SURFACE_PROB["D"]


def test_flexibility_table_is_not_karplus_schulz():
    """Karplus & Schulz's own no-rigid-neighbour value for Ala is 1.041.

    Theirs is a family of three scales indexed by the number of rigid
    neighbours; this is the single averaged scale that replaced it. The test
    pins the difference so the citation cannot drift back.
    """
    assert scales.VIHINEN_FLEXIBILITY["A"] == pytest.approx(0.984)
    assert scales.VIHINEN_FLEXIBILITY["A"] != pytest.approx(1.041)
    assert "Vihinen" in scales.__doc__
    # The superseded scale is named at the table, so a reader who arrives with
    # the old citation in hand finds out what happened.
    assert "Karplus" in inspect.getsource(scales)


def test_chou_fasman_ordering_is_the_one_in_the_text():
    """Asn, Gly and Pro are the strongest turn formers; Ile and Val the weakest.

    AAindex CHOP780203 carries the same twenty numbers under an assignment in
    which Ala and Glu are exchanged with others; this ordering is the one the
    paper states and the one IEDB implements.
    """
    pt = scales.CHOU_FASMAN_TURN
    top = sorted(pt, key=pt.get, reverse=True)[:5]
    assert set(top) == {"N", "G", "P", "D", "S"}
    bottom = sorted(pt, key=pt.get)[:3]
    assert set(bottom) == {"I", "V", "L"}


def test_residue_value_falls_back_to_the_scale_mean():
    for name, scale in scales.SCALES.items():
        assert scales.residue_value(scale, "X") == pytest.approx(
            scales.scale_mean(scale)), name
        assert scales.residue_value(scale, "a") == pytest.approx(scale["A"]), name


# --------------------------------------------------------------------------
# Alignment and transfer.
# --------------------------------------------------------------------------

REF = "MKTIIALSYIFCLVFAQDLPGNDNSTATLCLGHHAVPNGTLVKTITDDQIEVTNATELVQ"


def test_identical_sequences_align_one_to_one():
    hom = transfer.align(REF, REF, "SELF")
    assert hom.identity == pytest.approx(1.0)
    assert hom.aligned == len(REF)
    assert all(hom.offsets[i] == i for i in range(1, len(REF) + 1))


def test_a_template_with_a_leading_extension_is_offset_not_penalised():
    """A template carrying an extra signal peptide must still map residue for
    residue, because terminal gaps are free in a global alignment."""
    hom = transfer.align(REF, "MMMMM" + REF, "EXT")
    assert hom.identity == pytest.approx(1.0)
    assert hom.aligned == len(REF)
    assert hom.offsets[6] == 1
    assert hom.offsets[5 + len(REF)] == len(REF)


def test_an_internal_deletion_in_the_template_shifts_only_what_follows():
    template = REF[:20] + REF[25:]
    hom = transfer.align(REF, template, "DEL")
    assert hom.offsets[1] == 1
    assert hom.offsets[20] == 20
    # Template position 21 is reference position 26: the five missing residues
    # have no template counterpart and simply do not appear in the map.
    assert hom.offsets[21] == 26
    assert set(hom.offsets.values()).isdisjoint({21, 22, 23, 24, 25})


def test_identity_counts_only_aligned_pairs():
    """Five substitutions in sixty residues give an identity of 55/60.

    Counting over aligned pairs rather than over the template's length is what
    lets a template with an overhang or an internal deletion report the
    identity of the part that actually lines up.
    """
    template = list(REF)
    for i in (5, 15, 25, 35, 45):
        template[i] = "W" if REF[i] != "W" else "G"
    hom = transfer.align(REF, "".join(template), "FIVE")
    assert hom.aligned == len(REF)
    assert hom.identity == pytest.approx((len(REF) - 5) / len(REF))


def test_the_identity_floor_refuses_a_distant_template(monkeypatch):
    monkeypatch.setattr(transfer, "fetch_sequence",
                        lambda acc, cache=None, **kw: "A" * len(REF))
    with pytest.raises(StructureUnavailable, match="below the"):
        transfer.homology_for(REF, "POLYA")


def test_the_coverage_floor_refuses_a_fragment(monkeypatch):
    """A template that is a third of the antigen clears identity but not
    coverage, and must be refused rather than leave two thirds unmodelled
    without saying so."""
    fragment = REF[:20]
    monkeypatch.setattr(transfer, "fetch_sequence",
                        lambda acc, cache=None, **kw: fragment)
    with pytest.raises(StructureUnavailable, match="aligns over only"):
        transfer.homology_for(REF, "FRAG")


def test_a_close_template_passes_both_floors(monkeypatch):
    close = REF[:30] + "G" + REF[31:]
    monkeypatch.setattr(transfer, "fetch_sequence",
                        lambda acc, cache=None, **kw: close)
    hom = transfer.homology_for(REF, "CLOSE")
    assert hom.identity > 0.95
    assert hom.aligned == len(REF)


def test_every_curated_template_is_well_formed():
    for key, tpl in transfer.TEMPLATES.items():
        assert tpl.target == key
        assert "/" in key
        assert tpl.accession.isalnum() and tpl.accession.isupper()
        assert transfer.MIN_IDENTITY <= tpl.identity <= 1.0
        # UniRef50 is allowed: a template can sit outside the 90 % cluster
        # and still clear the identity floor, which is what happens for
        # influenza A neuraminidase.
        assert tpl.cluster.startswith(("UniRef90_", "UniRef50_"))
        assert tpl.note


def test_template_for_is_a_plain_lookup():
    assert transfer.template_for("piv3/F").accession == "P06828"
    assert transfer.template_for("nothing/here") is None


# --------------------------------------------------------------------------
# Composing a homology with an entry's own SIFTS map.
# --------------------------------------------------------------------------

def _cif(unp_acc, numbers):
    """Minimal mmCIF carrying one chain and a residue-level SIFTS block."""
    atoms = []
    for i, _ in enumerate(numbers, start=1):
        atoms.append(f"ATOM {i} C CA . ALA A 1 {i} ? "
                     f"{i * 3.8:.3f} 0.000 0.000 1.00 20.00 ? A {i} ALA CA 1")
    xref = [f"A {i} {n} {unp_acc}" for i, n in enumerate(numbers, start=1)]
    return (
        "data_test\n"
        "loop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n"
        "_atom_site.pdbx_formal_charge\n_atom_site.auth_asym_id\n"
        "_atom_site.auth_seq_id\n_atom_site.auth_comp_id\n"
        "_atom_site.auth_atom_id\n_atom_site.pdbx_PDB_model_num\n"
        + "\n".join(atoms) + "\n#\n"
        "loop_\n_pdbx_sifts_xref_db.asym_id\n_pdbx_sifts_xref_db.seq_id\n"
        "_pdbx_sifts_xref_db.unp_num\n_pdbx_sifts_xref_db.unp_acc\n"
        + "\n".join(xref) + "\n#\n")


def test_residue_map_without_homology_is_the_entry_sifts_map():
    text = _cif("P00001", [11, 12, 13])
    m = residue_map(text, "P00001")
    assert m[("A", "1")] == 11
    assert m[("A", "3")] == 13


def test_residue_map_with_homology_reads_the_template_accession():
    """The entry knows nothing of the antigen: its SIFTS block names the
    relative, and the alignment supplies the antigen's numbering."""
    text = _cif("P00002", [11, 12, 13])
    hom = Homology(template="P00002", identity=0.9, aligned=3,
                   offsets={11: 101, 12: 102, 13: 103})
    m = residue_map(text, "P00001", homology=hom)
    assert m == {("A", "1"): 101, ("A", "2"): 102, ("A", "3"): 103}


def test_template_residues_outside_the_alignment_are_dropped():
    text = _cif("P00002", [11, 12, 13])
    hom = Homology(template="P00002", identity=0.9, aligned=2,
                   offsets={11: 101, 13: 103})
    m = residue_map(text, "P00001", homology=hom)
    assert set(m.values()) == {101, 103}


def test_a_homology_that_shares_nothing_with_the_entry_is_refused():
    text = _cif("P00002", [11, 12, 13])
    hom = Homology(template="P00002", identity=0.9, aligned=1, offsets={99: 1})
    with pytest.raises(StructureUnavailable, match="aligns to"):
        residue_map(text, "P00001", homology=hom)


def test_a_record_carrying_a_homology_says_so():
    from episieve.structure import StructureRecord
    hom = Homology(template="P06828", identity=0.965, aligned=530, offsets={1: 1})
    rec = StructureRecord(pdb_id="8dg8", uniprot="A0A220QKJ4", title="t",
                          method="X-ray", resolution=2.5,
                          conformation="prefusion", homology=hom)
    assert rec.tier == "homologue"
    assert "transferred from P06828" in rec.describe()
    assert "96% identity" in rec.describe()
    plain = StructureRecord(pdb_id="4ccf", uniprot="P03420", title="t",
                            method="X-ray", resolution=2.65,
                            conformation="postfusion")
    assert plain.tier == "direct"
    assert "transferred" not in plain.describe()
    # A re-numbering through the antigen's own entry is direct evidence: the
    # coordinates are the antigen's, and only the residue numbers came
    # through an alignment. The tier is what a table reader filters on, so
    # calling it a homologue would say a different protein was measured.
    own = Homology(template="P0DTC2", identity=0.994, aligned=1273,
                   offsets={1: 1}, own_accession=True)
    renumbered = StructureRecord(pdb_id="7dwy", uniprot="P0DTC2", title="t",
                                 method="EM", resolution=3.0,
                                 conformation="prefusion", homology=own)
    assert renumbered.tier == "direct"
    assert "re-numbered through P0DTC2" in renumbered.describe()


def test_offsets_are_plain_integers():
    """numpy integers hash the same as python ones, but the map is written to
    JSON in the report and must not carry array scalars."""
    hom = transfer.align(REF, REF, "SELF")
    for k, v in hom.offsets.items():
        assert type(k) is int and type(v) is int
    assert np.isfinite(hom.identity)


# --------------------------------------------------------------------------
# The sequence cache.
# --------------------------------------------------------------------------

def test_a_truncated_cached_fasta_is_replaced_not_reused(tmp_path, monkeypatch):
    """A half-written FASTA parses as a complete, shorter sequence.

    If it were kept, every later run would align against the fragment, report a
    low identity and refuse the transfer, blaming the template for a failure
    that belongs to the download.
    """
    good = f">sp|P00001|TEST\n{REF}\n"
    bad = good[:40]                       # header plus a few residues, no newline
    path = tmp_path / "uniprot_P00001.fasta"
    path.write_text(bad + "\n" + bad)     # two headers: not one record
    calls = []

    class _Resp:
        text = good

    def _get(url, **kw):
        calls.append(url)
        return _Resp()

    monkeypatch.setattr(transfer.http, "get", _get)
    assert transfer.fetch_sequence("P00001", tmp_path) == REF
    assert calls, "the bad cache entry should have been refetched"
    assert path.read_text() == good
    # Second call is served from the repaired cache.
    assert transfer.fetch_sequence("P00001", tmp_path) == REF
    assert len(calls) == 1


def test_a_multi_record_download_is_refused(monkeypatch):
    class _Resp:
        text = f">a\n{REF}\n>b\n{REF}\n"

    monkeypatch.setattr(transfer.http, "get", lambda url, **kw: _Resp())
    with pytest.raises(StructureUnavailable, match="2 FASTA records"):
        transfer.fetch_sequence("P00002")


def test_no_partial_file_is_left_behind(tmp_path, monkeypatch):
    class _Resp:
        text = f">sp|P00003|TEST\n{REF}\n"

    monkeypatch.setattr(transfer.http, "get", lambda url, **kw: _Resp())
    transfer.fetch_sequence("P00003", tmp_path)
    assert [p.name for p in sorted(tmp_path.iterdir())] == ["uniprot_P00003.fasta"]


# --------------------------------------------------------------------------
# The antigen's own entry, when it annotates a different isolate.
# --------------------------------------------------------------------------

def test_an_identical_entry_needs_no_map(monkeypatch):
    monkeypatch.setattr(transfer, "fetch_sequence", lambda acc, cache=None: REF)
    assert transfer.own_numbering(REF, "P00001") is None


def test_a_deletion_in_the_entry_shifts_every_later_position(monkeypatch):
    # The influenza A haemagglutinin case: the catalogued entry is one residue
    # shorter than the RefSeq reference and the deletion is not at the end, so
    # taking the two numberings to coincide misplaces most of the protein.
    entry = REF[:40] + REF[41:]
    monkeypatch.setattr(transfer, "fetch_sequence", lambda acc, cache=None: entry)
    hom = transfer.own_numbering(REF, "P00001")
    assert hom is not None and hom.own_accession
    assert hom.offsets[40] == 40            # before the deletion, unchanged
    assert hom.offsets[41] == 42            # after it, one further along
    assert max(hom.offsets.values()) == len(REF)


def test_the_map_is_reported_as_re_numbering_not_as_a_transfer(monkeypatch):
    entry = REF[:40] + REF[41:]
    monkeypatch.setattr(transfer, "fetch_sequence", lambda acc, cache=None: entry)
    text = transfer.own_numbering(REF, "P00001").describe()
    assert text.startswith("re-numbered through P00001")
    assert "transferred" not in text


def test_an_entry_that_describes_another_protein_is_refused(monkeypatch):
    monkeypatch.setattr(transfer, "fetch_sequence",
                        lambda acc, cache=None: "M" + "A" * (len(REF) - 1))
    with pytest.raises(StructureUnavailable, match="does not describe"):
        transfer.own_numbering(REF, "P00001")


def test_the_entry_map_composes_with_the_entry_sifts_block(monkeypatch):
    # End to end on the mapping itself: a structure deposited under the
    # antigen's own accession, read in reference numbering.
    entry = REF[:40] + REF[41:]
    monkeypatch.setattr(transfer, "fetch_sequence", lambda acc, cache=None: entry)
    hom = transfer.own_numbering(REF, "P00001")
    text = _cif("P00001", [39, 40, 41])
    m = residue_map(text, "P00001", homology=hom)
    assert m == {("A", "1"): 39, ("A", "2"): 40, ("A", "3"): 42}


# --------------------------------------------------------------------------
# The alignment parameters, against the published method they are compared to


def _paper_aligner():
    """Cia 2023 Methods 2.3: Biopython local, BLOSUM62, EMBOSS gap costs."""
    from Bio.Align import PairwiseAligner, substitution_matrices

    a = PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.mode = "local"
    a.open_gap_score = -10.0
    a.extend_gap_score = -0.5
    return a


def _offsets(aligner, template, reference):
    aln = aligner.align(template, reference)[0]
    out = {}
    for (t0, t1), (r0, r1) in zip(*aln.aligned):
        for k in range(t1 - t0):
            out[int(t0) + k + 1] = int(r0) + k + 1
    return out


def test_the_aligner_parameters_are_pinned():
    # Three of them differ from the published method a transferred label is
    # compared against: mode, and both gap costs. The measured consequence is
    # recorded in the test below and in data/footprints/limits.md, so a change
    # here has to be argued rather than drifted into.
    aligner = transfer._aligner()
    assert aligner.mode == "global"
    # Setting end_gap_score makes the uniform open_gap_score unreadable, so
    # the internal costs are what there is to pin.
    assert aligner.open_internal_gap_score == -11.0
    assert aligner.extend_internal_gap_score == -1.0
    assert aligner.end_gap_score == 0.0
    assert aligner.substitution_matrix.alphabet.startswith("ARNDCQEGHILKMFPST")


def test_above_the_identity_floor_the_two_parameter_sets_agree():
    # Measured over the frozen label set: 50 (antigen, source) pairs, 27975
    # aligned positions, one position placed differently, and no antigen whose
    # transferred identical positions change at all. This reproduces the
    # regime on a synthetic pair: a near-identical full-length relative is
    # aligned identically by both.
    reference = ("MKTIIALSYIFCLVFAQDLPGNDNSTATLCLGHHAVPNGTLVKTITDDQIEVTNATELV"
                 "QSSSTGKICNNPHRILDGIDCTLIDALLGDPHCDVFQNETWDLFVERSKAFSNCYPYDV"
                 "PDYASLRSLVASSGTLEFITEGFTWTGVTQNGGSNACKRGPGSGFFSRLNWLTKSGSTY")
    relative = reference[:60] + "K" + reference[61:]
    ours = _offsets(transfer._aligner(), relative, reference)
    theirs = _offsets(_paper_aligner(), relative, reference)
    assert ours == theirs
    assert len(ours) == len(reference)


def test_below_the_identity_floor_they_need_not_agree():
    # The equivalence above is a consequence of the floor, not a property of
    # the parameters. Among the real pairs the floor excludes, HPIV-2
    # against the parainfluenza virus 5 and mumps glycoproteins at 0.40 to
    # 0.47 identity, up to 30 positions are placed differently and the
    # identical-position sets differ by 5 to 10. A synthetic pair of that
    # distance shows the same.
    import random

    rng = random.Random(20261208)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    reference = "".join(rng.choice(alphabet) for _ in range(300))
    relative = list(reference)
    for i in range(0, 300, 2):
        relative[i] = rng.choice(alphabet)
    # A deletion forces the gap costs to matter, which is where the parameters
    # part company.
    relative = "".join(relative[:140] + relative[150:])
    ours = _offsets(transfer._aligner(), relative, reference)
    theirs = _offsets(_paper_aligner(), relative, reference)
    assert ours != theirs
