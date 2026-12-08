# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The benchmark reconstruction's decisions, where they are easy to get wrong.

Reading contacts and accessibility out of coordinates either works or raises.
What fails quietly is the bookkeeping around it: an entry identifier converted
wrongly, a filter read in a way the paper does not say, a chain counted as
present when it is only named. Each of those yields a benchmark set that looks
right and is not, so each has a test here.
"""
import textwrap

import pytest

from episieve import benchset as bs
from episieve import structure


# --------------------------------------------------------------------------
# Entry identifiers


def test_both_identifier_forms_give_the_same_code():
    assert bs.pdb_code("pdb_00001a2y") == "1a2y"
    assert bs.pdb_code("1A2Y") == "1a2y"
    assert bs.pdb_code("  PDB_00007LKH ") == "7lkh"


def test_an_entry_with_no_short_form_is_an_error_not_a_guess():
    # The four-character space is finite and entries minted past it carry only
    # the extended identifier. Truncating one would name a different entry.
    with pytest.raises(bs.BenchsetError):
        bs.pdb_code("pdb_0001abcd")
    with pytest.raises(bs.BenchsetError):
        bs.pdb_code("not-an-entry")


# --------------------------------------------------------------------------
# The published filters


def _entry(resolution, r_factor):
    return bs.Experimental(pdb="x", released="2020/01/01", method="XRAY",
                           resolution=resolution, r_factor=r_factor)


def test_resolution_is_a_ceiling_and_a_missing_one_fails():
    assert _entry(2.0, 0.20).passes()
    assert _entry(3.0, 0.20).passes()
    assert not _entry(3.01, 0.20).passes()
    assert not _entry(None, 0.20).passes()


def test_the_r_factor_filter_has_two_readings_and_they_differ():
    # The published filter excludes an entry whose R-factor exceeds the limit.
    # Read literally it says nothing about an entry that reports none, which
    # is every cryo-EM entry; read as a requirement it excludes them all. The
    # two readings are kept apart rather than settled here.
    assert _entry(2.0, 0.31).passes() is False
    assert _entry(2.0, 0.31).passes(require_r_factor=True) is False
    assert _entry(2.0, None).passes() is True
    assert _entry(2.0, None).passes(require_r_factor=True) is False


def test_a_chain_needs_both_its_length_and_its_coverage():
    seq = "A" * 100
    full = bs.AntigenChain(pdb_id="x", chain="A", sequence=seq,
                           modelled=tuple(range(1, 101)))
    assert full.modelled_fraction == 1.0
    assert full.passes()

    thin = bs.AntigenChain(pdb_id="x", chain="A", sequence=seq,
                           modelled=tuple(range(1, 80)))
    assert thin.modelled_fraction == pytest.approx(0.79)
    assert not thin.passes()

    short = bs.AntigenChain(pdb_id="x", chain="A", sequence="A" * 49,
                            modelled=tuple(range(1, 50)))
    assert short.modelled_fraction == 1.0
    assert not short.passes()


def test_an_empty_chain_has_no_coverage_rather_than_dividing_by_zero():
    assert bs.AntigenChain(pdb_id="x", chain="A",
                           sequence="").modelled_fraction == 0.0


# --------------------------------------------------------------------------
# Entity numbering


_CIF = textwrap.dedent("""\
    data_test
    loop_
    _atom_site.group_PDB
    _atom_site.id
    _atom_site.label_atom_id
    _atom_site.label_comp_id
    _atom_site.label_asym_id
    _atom_site.label_entity_id
    _atom_site.label_seq_id
    _atom_site.auth_seq_id
    _atom_site.pdbx_PDB_ins_code
    _atom_site.auth_asym_id
    ATOM 1 CA ALA A 1 1   10 ? A
    ATOM 2 CA GLY A 1 2   11 ? A
    ATOM 3 CA SER A 1 7   20 ? A
    HETATM 4 O HOH B 2 .  99 ? A
    """)


def test_the_entity_index_follows_the_label_not_the_author_numbering():
    # The author numbering of an entry need not start at one, need not be
    # contiguous, and is not the sequence the clustering sees. label_seq_id is.
    index = bs.entity_positions(_CIF)
    assert index["A"][(10, " ")] == 1
    assert index["A"][(11, " ")] == 2
    assert index["A"][(20, " ")] == 7


def test_a_residue_outside_the_polymer_gets_no_entity_position():
    # A water or a ligand carries no label_seq_id, and inventing one for it
    # would shift every label after it.
    index = bs.entity_positions(_CIF)
    assert (99, " ") not in index["A"]


# --------------------------------------------------------------------------
# The cross-reference gate


def test_the_cross_reference_gate_can_be_waived_but_not_by_accident(tmp_path):
    # The benchmark reconstruction numbers residues by entity position and so
    # needs no SIFTS. Callers that do number by UniProt still get the check,
    # including on a cache hit: a file one caller stored must not reach the
    # other under the same name without it.
    # Over the size the cache treats as a real file, so the cache path is the
    # one under test rather than a download.
    (tmp_path / "1xxx_updated.cif").write_text("data_x\n" + "#\n" * 2000)
    with pytest.raises(structure.StructureUnavailable):
        structure.fetch_cif("1xxx", tmp_path)
    text = structure.fetch_cif("1xxx", tmp_path, require_sifts=False)
    assert text.startswith("data_x")


# --------------------------------------------------------------------------
# The thresholds are the published ones


def test_every_threshold_names_the_paper_it_came_from():
    assert bs.PUBLISHED == "10.1093/bib/bbac567"
    assert bs.MAX_RESOLUTION == 3.0
    assert bs.MAX_R_FACTOR == 0.30
    assert bs.MIN_MODELLED == 0.80
    assert bs.MIN_ANTIGEN_LENGTH == 50
    assert bs.SURFACE_RSA == 0.10
    assert bs.MIN_BURIAL == 0.05
    assert bs.CLUSTER_IDENTITY == 0.70
    assert bs.PUBLISHED in bs.__doc__


def test_the_surface_calculation_matches_the_one_used_elsewhere():
    # A number measured here has to be comparable with one measured by the
    # structure module, which means the same probe and the same sampling.
    import inspect
    sig = inspect.signature(structure.compute_tracks)
    assert bs.PROBE_RADIUS == sig.parameters["probe_radius"].default
    assert bs.SASA_POINTS == sig.parameters["n_points"].default


def test_an_assembly_is_read_in_author_chains_and_unioned_over_its_rows():
    """The entry's own assembly records say which chains form one molecule.

    Two copies of a complex in one asymmetric unit touch each other without
    being one molecule, so a contact across that boundary is a crystal
    contact. The records name chains by label identifier, which has to be
    translated, and one assembly may be spread over several rows.
    """
    cif = """data_test
loop_
_atom_site.group_PDB
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
ATOM A H 1
ATOM B L 1
ATOM C P 1
ATOM D Q 1
#
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 1 A,B
1 1 C
2 1 D
#
"""
    sets, expanded = bs.assembly_chains(cif)
    assert sets == (("H", "L", "P"), ("Q",))
    assert expanded is False


def test_an_assembly_built_by_a_symmetry_operator_is_flagged():
    cif = """data_test
loop_
_atom_site.group_PDB
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
ATOM A H 1
#
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 1,2 A
#
"""
    sets, expanded = bs.assembly_chains(cif)
    assert sets == (("H",),)
    assert expanded is True, "the coordinates hold only part of this assembly"


def test_an_entry_that_declares_no_assembly_imposes_no_restriction():
    cif = """data_test
loop_
_atom_site.group_PDB
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
ATOM A H 1
#
"""
    assert bs.assembly_chains(cif) == ((), False)


def _report(pdb_id, *, usable=False, needs_symmetry=False, crossings=()):
    from episieve.complexes import Antibody, EntryReport
    ab = (Antibody(pdb_id=pdb_id, chains=("H", "L"), residues=(1,),
                   germlines=("IGHV1-1",), sequences=("X",)),) if usable else ()
    return EntryReport(pdb_id=pdb_id, antibodies=ab,
                       needs_symmetry=needs_symmetry, crossings=crossings)


def test_an_entry_holding_part_of_an_assembly_is_not_a_negative():
    """A coverage verdict must not be drawn from an incomplete file.

    Where the coordinates hold only part of an assembly, "no footprint here"
    is a fact about the deposited file, not about the antigen.
    """
    from episieve.complexes import Harvest

    harvest = Harvest(uniprot="P00001", reports=(
        _report("1aaa", usable=True),
        _report("2bbb"),
        _report("3ccc", needs_symmetry=True),
        _report("4ddd", crossings=(("K", ("G", "I"), 9),)),
    ))
    assert harvest.entries_used == 1
    assert harvest.inconclusive == ("3ccc", "4ddd")
    assert harvest.conclusive_negatives == ("2bbb",)


def test_a_usable_entry_is_never_counted_as_inconclusive():
    from episieve.complexes import Harvest

    harvest = Harvest(uniprot="P00001", reports=(
        _report("1aaa", usable=True, needs_symmetry=True),))
    assert harvest.inconclusive == ()
    assert harvest.conclusive_negatives == ()


def test_the_depositor_s_reference_is_read_per_author_chain():
    """``_struct_ref_seq`` names the author chain, so no coordinate join.

    Needed because finding an unbound structure of the same protein has to be
    done for every antigen of a large set, and reading the coordinate table a
    second time for each would dominate the cost.
    """
    cif = """data_test
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.pdbx_PDB_id_code
_struct_ref_seq.pdbx_strand_id
_struct_ref_seq.pdbx_db_accession
1 1 1TST A P01635
2 2 1TST B P00698
3 3 1TST C 1TST
4 4 1TST D AAB12345
#
"""
    declared = structure.declared_accessions(cif)
    assert declared == {"A": ("P01635",), "B": ("P00698",),
                        "C": ("1TST",), "D": ("AAB12345",)}

    # A chain with no database reference carries the entry's own identifier,
    # and a GenBank accession is not a UniProt one. Neither names a protein
    # an unbound-structure search could use.
    assert structure.uniprot_only(declared) == {"A": ("P01635",),
                                                "B": ("P00698",)}


def test_an_entry_with_no_sequence_reference_gives_an_empty_mapping():
    assert structure.declared_accessions("data_test\n#\n") == {}
    assert structure.uniprot_only({}) == {}
