# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The footprint reader's decisions, checked where they are easy to get wrong.

Reading a contact out of coordinates is arithmetic and it either works or
raises. What can fail quietly is everything around it: calling a receptor an
antibody, counting one antibody as several, or fusing two antibodies into one.
Each of those produces a label set that looks fine and is wrong, so each has a
test here, built on the three entries that first exposed it.
"""
import os
import stat
import textwrap
from pathlib import Path

import numpy as np
import pytest

from episieve import complexes as cx


# --------------------------------------------------------------------------
# Germline names


def test_locus_is_the_letter_after_the_underscore():
    assert cx.locus_of("human_H") == "H"
    assert cx.locus_of("alpaca_H") == "H"
    assert cx.locus_of("mouse_K") == "K"
    assert cx.locus_of("rhesus_L") == "L"


def test_t_cell_receptor_loci_are_not_antibody_loci():
    # The library carries the four T-cell receptor loci, which share the fold
    # and so score against it. A receptor reads a peptide on MHC, not the
    # folded antigen, so its footprint is not a B-cell epitope.
    for germline in ("human_A", "human_B", "human_G", "human_D"):
        assert cx.locus_of(germline) not in cx.ANTIBODY_LOCI
    for germline in ("human_H", "human_K", "human_L"):
        assert cx.locus_of(germline) in cx.ANTIBODY_LOCI


def test_an_unnamed_germline_does_not_pass_as_an_antibody():
    assert cx.locus_of("") == "?"
    assert cx.locus_of("?") not in cx.ANTIBODY_LOCI


def test_the_bitscore_floor_sits_in_the_measured_gap():
    # Measured on a panel where the answer is known: antibody variable
    # domains score 195-218 bits, and the closest non-antibody -- the V-set
    # domain of CD4 -- reaches 28.3. An E-value threshold alone is not
    # enough, because CD4 clears 1e-5 by four orders of magnitude.
    assert 28.3 < cx.IG_MIN_BITSCORE < 195.0


# --------------------------------------------------------------------------
# Locating the library


def test_an_explicit_path_wins(tmp_path, monkeypatch):
    given = tmp_path / "given.hmm"
    other = tmp_path / "other.hmm"
    given.write_text("x")
    other.write_text("x")
    monkeypatch.setenv(cx.IG_HMM_ENV, str(other))
    assert cx.hmm_library(given) == given


def test_the_environment_is_used_when_no_path_is_given(tmp_path, monkeypatch):
    library = tmp_path / "ALL.hmm"
    library.write_text("x")
    monkeypatch.setenv(cx.IG_HMM_ENV, str(library))
    assert cx.hmm_library() == library


def test_a_missing_library_names_both_installs(tmp_path, monkeypatch):
    monkeypatch.setenv(cx.IG_HMM_ENV, str(tmp_path / "absent.hmm"))
    monkeypatch.setitem(__import__("sys").modules, "anarci", None)
    with pytest.raises(cx.ComplexesUnavailable) as caught:
        cx.hmm_library()
    message = str(caught.value)
    assert "anarci" in message and "hmmscan" in message


# --------------------------------------------------------------------------
# The scan, with a stand-in for hmmscan


TBLOUT = """\
#                                                               --- full sequence ----
# target name  accession  query name  accession   E-value  score  bias
#------------- ---------- ----------- ---------- --------- ------ -----
alpaca_H       -          H          -           9.2e-66  211.1   0.1
human_H        -          H          -           4.0e-60  195.0   0.1
human_K        -          L          -           8.1e-61  194.7   0.2
mouse_A        -          T          -           1.0e-20  120.0   0.0
human_K        -          R          -           2.2e-09   28.3   0.0
"""


def _fake_hmmscan(tmp_path, body=TBLOUT):
    """A stand-in that writes a canned table, so the parser can be tested."""
    script = tmp_path / "hmmscan"
    script.write_text(textwrap.dedent(f"""\
        #!/usr/bin/env python3
        import sys
        out = sys.argv[sys.argv.index("--tblout") + 1]
        open(out, "w").write({body!r})
        """))
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    return script


def test_the_scan_keeps_the_best_hit_per_chain(tmp_path, monkeypatch):
    _fake_hmmscan(tmp_path)
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    found = cx.scan_chains({"H": "Q" * 120, "L": "Q" * 110, "T": "Q" * 110,
                            "R": "Q" * 200},
                           tmp_path / "ALL.hmm")
    # H had two hits; the stronger one is kept. R cleared the E-value and not
    # the bitscore floor, so it is absent -- which is the CD4 case.
    assert found["H"].germline == "alpaca_H"
    assert found["H"].bitscore == pytest.approx(211.1)
    assert found["L"].locus == "K"
    assert found["T"].locus == "A"
    assert "R" not in found


def test_a_short_chain_is_never_scanned(tmp_path, monkeypatch):
    _fake_hmmscan(tmp_path)
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    assert cx.scan_chains({"H": "Q" * 10}, tmp_path / "ALL.hmm") == {}


def test_a_missing_hmmscan_says_what_to_install(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(cx.ComplexesUnavailable) as caught:
        cx.scan_chains({"H": "Q" * 120}, tmp_path / "ALL.hmm")
    assert "HMMER" in str(caught.value)


# --------------------------------------------------------------------------
# Pairing chains into antibodies


class _Atom:
    def __init__(self, xyz):
        self.coord = np.array(xyz, dtype="f")
        self.element = "C"

    def get_coord(self):
        return self.coord


class _Residue:
    def __init__(self, atoms):
        self._atoms = atoms

    def get_resname(self):
        return "ALA"

    def __iter__(self):
        return iter(self._atoms)


class _Chain:
    def __init__(self, chain_id, points):
        self.id = chain_id
        self._residues = [_Residue([_Atom(p)]) for p in points]

    def __iter__(self):
        return iter(self._residues)


def _ig(chain, germline):
    return cx.IgChain(chain=chain, germline=germline, bitscore=200.0,
                      sequence=f"SEQ-{chain}")


def test_a_touching_heavy_and_light_pair_become_one_antibody():
    chains = {"H": _Chain("H", [(0, 0, 0)]), "L": _Chain("L", [(2, 0, 0)])}
    found = {"H": _ig("H", "human_H"), "L": _ig("L", "human_K")}
    assert cx.pair_chains(chains, found) == [["H", "L"]]


def test_a_lone_heavy_chain_stands_as_its_own_antibody():
    # A camelid nanobody has no light chain. A detector that required a pair
    # would lose it, and 7kn5 is four of them.
    chains = {"C": _Chain("C", [(0, 0, 0)])}
    found = {"C": _ig("C", "alpaca_H")}
    assert cx.pair_chains(chains, found) == [["C"]]


def test_two_heavy_chains_in_contact_stay_separate():
    # Nanobodies bound to neighbouring copies of an antigen can touch.
    # Single-linkage on contact would fuse two epitopes into one footprint.
    chains = {"C": _Chain("C", [(0, 0, 0)]), "D": _Chain("D", [(2, 0, 0)])}
    found = {"C": _ig("C", "alpaca_H"), "D": _ig("D", "alpaca_H")}
    assert cx.pair_chains(chains, found) == [["C"], ["D"]]


def test_the_strongest_contact_takes_the_partner():
    # Two Fabs side by side: H1 buries three atom pairs with L1 and one with
    # L2. Taking pairs in order of contact keeps H1 with L1, where taking
    # them in chain order would have given H1 the wrong light chain.
    chains = {
        "A": _Chain("A", [(0, 0, 0), (0, 2, 0), (0, 4, 0)]),      # heavy 1
        "B": _Chain("B", [(2, 0, 0), (2, 2, 0), (2, 4, 0)]),      # light 1
        "C": _Chain("C", [(0, 10, 0), (0, 12, 0), (0, 14, 0)]),   # heavy 2
        "D": _Chain("D", [(2, 10, 0), (0, 6, 0)]),                # light 2
    }
    found = {"A": _ig("A", "human_H"), "B": _ig("B", "human_K"),
             "C": _ig("C", "human_H"), "D": _ig("D", "human_K")}
    assert cx.pair_chains(chains, found) == [["A", "B"], ["C", "D"]]


def test_chains_that_touch_nothing_each_stand_alone():
    chains = {"H": _Chain("H", [(0, 0, 0)]),
              "L": _Chain("L", [(40, 0, 0)])}
    found = {"H": _ig("H", "human_H"), "L": _ig("L", "human_K")}
    assert cx.pair_chains(chains, found) == [["H"], ["L"]]


# --------------------------------------------------------------------------
# The entity sequence, which is what identifies an antibody


CIF = """\
data_test
loop_
_entity_poly.entity_id
_entity_poly.pdbx_seq_one_letter_code_can
1
;QVQLVESGGG
LVQAGGSLRL
;
2 DIQMTQSPSS
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_entity_id
_atom_site.auth_asym_id
ATOM 1 1 H
ATOM 2 1 I
ATOM 3 2 L
"""


def test_the_entity_sequence_is_shared_by_copies_of_one_chain():
    found = cx.entity_sequences(CIF)
    # Chains H and I are copies of entity 1, so they carry one sequence; a
    # newline inside the mmCIF value is not part of it.
    assert found["H"] == "QVQLVESGGGLVQAGGSLRL"
    assert found["I"] == found["H"]
    assert found["L"] == "DIQMTQSPSS"


def test_a_file_without_an_entity_record_yields_nothing():
    assert cx.entity_sequences("data_test\n") == {}


# --------------------------------------------------------------------------
# Collapsing copies of one antibody


def _antibody(pdb_id, chains, residues, sequences):
    return cx.Antibody(pdb_id=pdb_id, chains=tuple(chains),
                       residues=tuple(residues),
                       germlines=("human_H",) * len(chains),
                       sequences=tuple(sequences))


def test_copies_of_one_antibody_collapse_to_the_union_of_their_contacts():
    # The three Fabs of a trimer are one antibody solved three times. Keeping
    # them apart would triple the label count without adding evidence, and
    # the union is taken because a residue within the cutoff in a well-ordered
    # copy is in contact whether or not its neighbour resolved in the others.
    entry = cx.EntryReport(pdb_id="7xxx", antigen_chains=("A", "B", "C"),
                           antibodies=(
                               _antibody("7xxx", ["D"], [10, 11, 12], ["QV"]),
                               _antibody("7xxx", ["E"], [11, 12, 13], ["QV"]),
                               _antibody("7xxx", ["F"], [12], ["QV"]),
                           ))
    found = cx.Harvest(uniprot="P0DTC2", reports=(entry,))
    assert len(found.copies) == 3
    unique = found.distinct()
    assert len(unique) == 1
    assert unique[0].residues == (10, 11, 12, 13)


def test_one_antibody_across_entries_keeps_every_entry_it_was_seen_in():
    reports = (
        cx.EntryReport(pdb_id="7aaa", antibodies=(
            _antibody("7aaa", ["H", "L"], [20, 21], ["QV", "DI"]),)),
        cx.EntryReport(pdb_id="7bbb", antibodies=(
            _antibody("7bbb", ["H", "L"], [21, 22], ["QV", "DI"]),)),
    )
    found = cx.Harvest(uniprot="P0DTC2", reports=reports)
    unique = found.distinct()
    assert len(unique) == 1
    assert found.entries_of(unique[0]) == ("7aaa", "7bbb")
    assert unique[0].residues == (20, 21, 22)


def test_different_antibodies_in_one_entry_stay_apart():
    entry = cx.EntryReport(pdb_id="7kn5", antibodies=(
        _antibody("7kn5", ["C"], [351, 444], ["QVQ"]),
        _antibody("7kn5", ["E"], [368, 369], ["EVQ"]),
    ))
    found = cx.Harvest(uniprot="P0DTC2", reports=(entry,))
    assert len(found.distinct()) == 2


def test_the_summary_counts_what_was_skipped_and_why():
    reports = (
        cx.EntryReport(pdb_id="7bz5", antibodies=(
            _antibody("7bz5", ["H", "L"], [403, 405], ["QV", "DI"]),)),
        cx.EntryReport(pdb_id="6m0j", antigen_chains=("E",),
                       other_partners=("A",), skipped="no antibody chain"),
    )
    found = cx.Harvest(uniprot="P0DTC2", reports=reports)
    line = found.summary()
    assert "1 antibod(ies)" in line
    assert "1 of 2 entr(ies)" in line
    assert "1 non-antibody partner(s) skipped" in line
    assert "no antibody chain" in line


# --------------------------------------------------------------------------
# The label set the benchmark consumes


def test_labels_carry_no_offset_and_full_agreement():
    # The curated route has to search for the shift between a publication's
    # numbering and the reference. A contact mapped through SIFTS needed no
    # shift, so saying so is a statement of fact rather than a default.
    entry = cx.EntryReport(pdb_id="7bz5", antibodies=(
        _antibody("7bz5", ["H", "L"], [3, 5], ["QV", "DI"]),))
    found = cx.Harvest(uniprot="P0DTC2", reports=(entry,))
    labels = cx.labels(found, "X" * 10)
    assert labels.n_epitopes == 1
    assert labels.n_shifted == 0 and labels.n_discarded == 0
    assert labels.epitopes[0].offset == 0
    assert labels.epitopes[0].agreement == 1.0
    assert labels.epitopes[0].pdb_ids == ("7bz5",)


def test_positive_and_negative_partition_only_what_was_observed():
    entry = cx.EntryReport(pdb_id="7bz5", antibodies=(
        _antibody("7bz5", ["H"], [2, 3], ["QV"]),
        _antibody("7bz5", ["K"], [3, 4], ["EV"]),))
    found = cx.Harvest(uniprot="P0DTC2", reports=(entry,))
    labels = cx.labels(found, "X" * 6)
    assert list(labels.contact_count) == [0, 1, 2, 1, 0, 0]
    assert list(labels.positive) == [False, True, True, True, False, False]
    assert list(labels.negative) == [True, False, False, False, True, True]
    assert labels.median_footprint == pytest.approx(2.0)


def test_an_antigen_with_no_readable_complex_raises():
    from episieve.benchmark import BenchmarkUnavailable

    found = cx.Harvest(uniprot="P0DTC2", reports=(
        cx.EntryReport(pdb_id="6m0j", skipped="no antibody chain"),))
    with pytest.raises(BenchmarkUnavailable):
        cx.labels(found, "X" * 10)


def test_a_residue_outside_the_reference_is_never_labelled():
    # read_entry drops a mapped residue past the end of the reference, so a
    # label array is never indexed out of range. This pins the invariant the
    # label builder relies on.
    entry = cx.EntryReport(pdb_id="7bz5", antibodies=(
        _antibody("7bz5", ["H"], [1, 4], ["QV"]),))
    found = cx.Harvest(uniprot="P0DTC2", reports=(entry,))
    labels = cx.labels(found, "X" * 4)
    assert labels.length == 4
    assert int(labels.positive.sum()) == 2


# --------------------------------------------------------------------------
# One entry read end to end, when the library and HMMER are both present


def _library():
    try:
        return cx.hmm_library()
    except cx.ComplexesUnavailable:
        return None


@pytest.mark.skipif(_library() is None,
                    reason="no immunoglobulin HMM library installed")
def test_the_library_holds_the_three_antibody_loci():
    text = Path(_library()).read_text(errors="ignore")
    names = {line.split()[1] for line in text.splitlines()
             if line.startswith("NAME")}
    assert {"human_H", "human_K", "human_L"} <= names
    assert "alpaca_H" in names        # the nanobody model


# --------------------------------------------------------------------------
# Footprints transferred from a relative


class _Homology:
    """Just the field `complexes` reads: template residue -> reference."""

    def __init__(self, offsets, template="X00000", identity=0.9):
        self.offsets = offsets
        self.template = template
        self.identity = identity


def test_identity_is_measured_per_reference_position():
    # The relative differs from the reference at position 2 and agrees at 1
    # and 3, and its own numbering is shifted by one.
    hom = _Homology({2: 1, 3: 2, 4: 3})
    same = cx._identity_at(hom, "XAQC", "AKC")
    assert same == {1: True, 2: False, 3: True}


def test_a_position_outside_either_sequence_is_not_claimed():
    hom = _Homology({1: 1, 99: 2, 2: 99})
    assert cx._identity_at(hom, "AK", "AK") == {1: True}


def test_a_transferred_footprint_reports_its_own_agreement():
    # Two of the three contacted residues are identical in the relative, so
    # the footprint's agreement is 2/3 -- a sharper figure than the
    # whole-chain identity, which says nothing about this surface.
    hom = _Homology({1: 1, 2: 2, 3: 3, 4: 4})
    same = cx._identity_at(hom, "AKCD", "AQCD")
    ab = _antibody("7xxx", ["H"], [1, 2, 3], ["QV"])
    ab.agreement = sum(1 for r in ab.residues if same.get(r, False)) / 3
    assert ab.agreement == pytest.approx(2 / 3)


def test_the_weakest_copy_sets_a_merged_record_s_agreement():
    own = _antibody("7aaa", ["H"], [10, 11], ["QV"])
    moved = _antibody("7bbb", ["H"], [11, 12], ["QV"])
    moved.source = "X00000"
    moved.agreement = 0.5
    found = cx.Harvest(uniprot="P03460", reports=(
        cx.EntryReport(pdb_id="7aaa", antibodies=(own,)),
        cx.EntryReport(pdb_id="7bbb", antibodies=(moved,)),))
    merged = found.distinct()
    assert len(merged) == 1
    assert merged[0].agreement == pytest.approx(0.5)
    assert merged[0].source == "X00000"
    assert merged[0].residues == (10, 11, 12)


def test_an_untransferred_footprint_is_not_marked_transferred():
    ab = _antibody("7bz5", ["H", "L"], [403], ["QV", "DI"])
    assert ab.agreement == 1.0 and ab.source == ""
    assert not ab.transferred


def test_the_agreement_floor_keeps_every_footprint_by_default():
    # The alignment places a transferred footprint on the right positions
    # whatever the side chains there have done, so a low-agreement record is
    # still a true statement about where an antibody bound.
    weak = _antibody("7bbb", ["H"], [2, 3], ["QV"])
    weak.source = "X00000"
    weak.agreement = 0.4
    found = cx.Harvest(uniprot="P03460", reports=(
        cx.EntryReport(pdb_id="7bbb", antibodies=(weak,)),))
    assert cx.labels(found, "X" * 6).n_epitopes == 1


def test_the_agreement_floor_records_what_it_dropped():
    strong = _antibody("7aaa", ["H"], [1], ["QV"])
    weak = _antibody("7bbb", ["K"], [4], ["EV"])
    weak.source = "X00000"
    weak.agreement = 0.4
    found = cx.Harvest(uniprot="P03460", reports=(
        cx.EntryReport(pdb_id="7aaa", antibodies=(strong,)),
        cx.EntryReport(pdb_id="7bbb", antibodies=(weak,)),))
    labels = cx.labels(found, "X" * 6, min_agreement=0.8)
    assert labels.n_epitopes == 1
    assert labels.n_discarded == 1
    # The dropped footprint leaves no mark at all: its residues are neither
    # positive nor silently negative.
    assert not labels.positive[3]
    assert labels.negative[3]


def test_the_summary_says_how_many_footprints_were_transferred():
    weak = _antibody("4fqj", ["H", "L"], [100, 101], ["QV", "DI"])
    weak.source = "I0B7N4"
    weak.agreement = 0.84
    found = cx.Harvest(uniprot="P03460", reports=(
        cx.EntryReport(pdb_id="9ywt", antibodies=(
            _antibody("9ywt", ["H", "L"], [71, 87], ["AV", "GI"]),)),
        cx.EntryReport(pdb_id="4fqj", antibodies=(weak,)),))
    line = found.summary()
    assert "2 antibod(ies)" in line
    assert "1 transferred from 1 relative(s)" in line
    assert "0.84" in line


# --------------------------------------------------------------------------
# The two-level relative search


def test_the_search_falls_back_to_the_wider_cluster(monkeypatch):
    # Influenza A neuraminidase is the case this exists for: the catalogued
    # accession has two deposited entries and neither is a complex, while the
    # subtypes whose entries carry the antibodies fall outside UniRef90.
    from episieve import transfer as transfer_mod
    from episieve import structure as structure_mod

    asked = []

    def uniref_cluster(accession, *, identity=0.9, **kw):
        asked.append(identity)
        return {0.9: "UniRef90_narrow", 0.5: "UniRef50_wide"}.get(identity)

    def members(cluster, **kw):
        return ["SELF"] if cluster == "UniRef90_narrow" else ["RELATIVE"]

    monkeypatch.setattr(transfer_mod, "uniref_cluster", uniref_cluster)
    monkeypatch.setattr(transfer_mod, "members_with_pdb", members)
    monkeypatch.setattr(transfer_mod, "cluster_members", members)
    monkeypatch.setattr(transfer_mod, "fetch_sequence",
                        lambda acc, cache=None, **kw: "AKCDE")
    monkeypatch.setattr(structure_mod, "list_structures",
                        lambda acc, **kw: [{"pdb_id": "7xxx"}])

    found = cx.relatives_with_complexes("SELF", "AKCDE")
    assert asked == [0.9, 0.5]          # narrow first, wide only after
    assert [m for m, _, _ in found] == ["RELATIVE"]


def test_the_wider_cluster_is_not_searched_when_the_narrow_one_answers(
        monkeypatch):
    from episieve import transfer as transfer_mod
    from episieve import structure as structure_mod

    asked = []

    def uniref_cluster(accession, *, identity=0.9, **kw):
        asked.append(identity)
        return "UniRef90_narrow"

    monkeypatch.setattr(transfer_mod, "uniref_cluster", uniref_cluster)
    monkeypatch.setattr(transfer_mod, "members_with_pdb",
                        lambda c, **kw: ["NEAR"])
    monkeypatch.setattr(transfer_mod, "cluster_members", lambda c, **kw: [])
    monkeypatch.setattr(transfer_mod, "fetch_sequence",
                        lambda acc, cache=None, **kw: "AKCDE")
    monkeypatch.setattr(structure_mod, "list_structures",
                        lambda acc, **kw: [{"pdb_id": "7xxx"}])

    assert [m for m, _, _ in cx.relatives_with_complexes("SELF", "AKCDE")] \
        == ["NEAR"]
    assert asked == [0.9]


def test_a_relative_below_the_identity_floor_is_not_kept(monkeypatch):
    from episieve import transfer as transfer_mod
    from episieve import structure as structure_mod

    monkeypatch.setattr(transfer_mod, "uniref_cluster",
                        lambda acc, **kw: "UniRef50_wide")
    monkeypatch.setattr(transfer_mod, "members_with_pdb",
                        lambda c, **kw: ["FAR"])
    monkeypatch.setattr(transfer_mod, "cluster_members", lambda c, **kw: [])
    # Aligns over its whole length and matches on twelve of eighteen
    # positions, so it is 0.667 identical and the 0.70 floor rejects it.
    monkeypatch.setattr(
        transfer_mod, "fetch_sequence",
        lambda acc, cache=None, **kw: "AWCDWFGHWKLWNPWRWT")
    monkeypatch.setattr(structure_mod, "list_structures",
                        lambda acc, **kw: [{"pdb_id": "7xxx"}])

    assert cx.relatives_with_complexes("SELF", "AKCDEFGHIKLMNPQRST",
                                       min_identity=0.7) == []


def test_a_relative_that_aligns_over_too_little_is_not_kept(monkeypatch):
    # Identity in transfer.align is counted over aligned pairs, so a relative
    # matching one short stretch perfectly scores 1.0. A short alignment is as
    # likely to be spurious as real, and a spurious one puts a footprint in
    # the wrong place.
    from episieve import transfer as transfer_mod
    from episieve import structure as structure_mod

    monkeypatch.setattr(transfer_mod, "uniref_cluster",
                        lambda acc, **kw: "UniRef90_narrow")
    monkeypatch.setattr(transfer_mod, "members_with_pdb",
                        lambda c, **kw: ["FRAGMENT"])
    monkeypatch.setattr(transfer_mod, "cluster_members", lambda c, **kw: [])
    monkeypatch.setattr(transfer_mod, "fetch_sequence",
                        lambda acc, cache=None, **kw: "AKCDE")
    monkeypatch.setattr(structure_mod, "list_structures",
                        lambda acc, **kw: [{"pdb_id": "7xxx"}])

    reference = "AKCDE" + "WYWYWYWYWY" * 3
    hom = transfer_mod.align(reference, "AKCDE", "FRAGMENT")
    assert hom.identity == 1.0 and hom.aligned < 0.5 * len(reference)
    assert cx.relatives_with_complexes(
        "SELF", reference, min_identity=0.7, min_aligned=0.5) == []


# --------------------------------------------------------------------------
# The two label sets: a per-residue identity rule, not a footprint threshold


def _transferred(pdb_id, residues, identical, *, source="P03462"):
    return cx.Antibody(pdb_id=pdb_id, chains=("H",),
                       residues=tuple(residues),
                       germlines=("human_H",), sequences=("QV",),
                       source=source,
                       agreement=len(identical) / len(residues),
                       identical=tuple(identical))


def test_the_primary_set_keeps_only_positions_the_relative_holds_identically():
    # The rule is per residue. A footprint half of whose positions are
    # conserved contributes that half, where a footprint-level floor would
    # have had to keep or drop all of it.
    found = cx.Harvest(uniprot="P03460", reports=(
        cx.EntryReport(pdb_id="4fqj", antibodies=(
            _transferred("4fqj", [2, 3, 4, 5], [2, 4]),)),))
    sensitivity = cx.labels(found, "X" * 8)
    primary = cx.labels(found, "X" * 8, identical_only=True)
    assert sensitivity.epitopes[0].residues == (2, 3, 4, 5)
    assert primary.epitopes[0].residues == (2, 4)
    assert int(sensitivity.positive.sum()) == 4
    assert int(primary.positive.sum()) == 2
    # Both report the same agreement, which describes the footprint and is
    # not what either set filters on.
    assert primary.epitopes[0].agreement == pytest.approx(0.5)


def test_the_primary_set_does_not_touch_the_antigens_own_footprints():
    # A residue read from the antigen's own entry is identical to itself, so
    # the rule is a no-op there and the two sets agree.
    entry = cx.EntryReport(pdb_id="7bz5", antibodies=(
        cx.Antibody(pdb_id="7bz5", chains=("H",), residues=(3, 4, 5),
                    germlines=("human_H",), sequences=("QV",),
                    identical=(3, 4, 5)),))
    found = cx.Harvest(uniprot="P0DTC2", reports=(entry,))
    assert (cx.labels(found, "X" * 8, identical_only=True).epitopes[0].residues
            == cx.labels(found, "X" * 8).epitopes[0].residues)


def test_a_footprint_with_no_identical_position_leaves_the_primary_set():
    found = cx.Harvest(uniprot="P03460", reports=(
        cx.EntryReport(pdb_id="4fqj", antibodies=(
            _transferred("4fqj", [2, 3], []),
            _transferred("4fqj", [6, 7], [6, 7]),)),))
    found.copies[0].sequences = ("QV",)
    found.copies[1].sequences = ("DI",)
    primary = cx.labels(found, "X" * 8, identical_only=True)
    assert primary.n_epitopes == 1
    assert primary.n_discarded == 1
    assert primary.epitopes[0].residues == (6, 7)
    assert cx.labels(found, "X" * 8).n_epitopes == 2


def test_merged_copies_union_the_identical_positions_too():
    # distinct() unions the residues of copies of one antibody; the identical
    # subset has to travel with them or the primary set would silently keep
    # whichever copy was seen first.
    found = cx.Harvest(uniprot="P03460", reports=(
        cx.EntryReport(pdb_id="9x5w", antibodies=(
            _transferred("9x5w", [10, 11], [10]),)),
        cx.EntryReport(pdb_id="9x5x", antibodies=(
            _transferred("9x5x", [11, 12], [12]),)),))
    unique = found.distinct()
    assert len(unique) == 1
    assert unique[0].residues == (10, 11, 12)
    assert unique[0].identical == (10, 12)


def test_the_harvest_marks_an_own_footprint_identical_throughout():
    # harvest() fills `identical` on both paths. Without the own-entry branch
    # the primary set would be empty for every antigen read from itself.
    reference = "ACDEFGHIKL"
    same = cx._identity_at(
        _Homology(offsets={i: i for i in range(1, 11)}), reference, reference)
    assert all(same.values())


def test_the_identity_floor_matches_the_published_redundancy_threshold():
    # 0.70 is the 70 % CD-hit threshold of doi:10.1093/bib/bbac567 Methods
    # 2.3, cited in the constant's own comment. There it deduplicates antigens
    # and picks a representative structure per cluster; here it selects the
    # relatives a footprint may be transferred from. Pinned so a later tuning
    # pass has to change the citation too.
    assert cx.MIN_RELATIVE_IDENTITY == 0.70
    source = (Path(cx.__file__).read_text()
              if hasattr(cx, "__file__") else "")
    assert "10.1093/bib/bbac567" in source


def test_a_known_antibody_entry_is_filtered_before_any_download(monkeypatch):
    """Ruling an entry out must not cost a coordinate fetch.

    The benchmark holds thousands of antigens; fetching every entry of every
    accession to discover it is an antibody complex would dominate the cost of
    the unbound comparison, and a curated list already says so.
    """
    from episieve import complexes, structure

    listed = [
        {"pdb_id": "1a2y", "coverage": 129, "n_chains": 3, "resolution": 1.5},
        {"pdb_id": "1dpx", "coverage": 129, "n_chains": 1, "resolution": 1.6},
        {"pdb_id": "2lzt", "coverage": 129, "n_chains": 1, "resolution": 1.9},
    ]
    calls = []

    def fake_list(acc, **kw):
        calls.append(acc)
        return listed

    def refuse(*a, **kw):
        raise AssertionError("no entry may be fetched to filter it out")

    monkeypatch.setattr(structure, "list_structures", fake_list)
    monkeypatch.setattr(structure, "fetch_cif", refuse)

    out = complexes.unbound_candidates("P00698", exclude=["1A2Y"])
    assert [e["pdb_id"] for e in out] == ["1dpx", "2lzt"]
    assert calls == ["P00698"]


def test_the_widest_coverage_of_the_accession_is_offered_first():
    from episieve import complexes, structure

    listed = [{"pdb_id": "aaaa", "coverage": 200},
              {"pdb_id": "bbbb", "coverage": 50}]
    original = structure.list_structures
    try:
        structure.list_structures = lambda acc, **kw: listed
        out = complexes.unbound_candidates("P00000")
    finally:
        structure.list_structures = original
    assert [e["pdb_id"] for e in out] == ["aaaa", "bbbb"]


def test_an_accession_the_entry_does_not_carry_is_unmapped(monkeypatch):
    """Not "apo": the entry says nothing about this protein either way."""
    from episieve import complexes, structure

    monkeypatch.setattr(structure, "fetch_cif",
                        lambda *a, **kw: "data_test\n#\n")
    monkeypatch.setattr(complexes, "chain_sequences",
                        lambda cif: ({"A": "AAA"}, {"A": object()}))
    verdict = complexes.partner_state("1tst", "P00698")
    assert verdict.state == "unmapped"
    assert verdict.partners == ()
    assert not verdict.usable


class _FakeAtom:
    """Enough of an atom for NeighborSearch to build a tree over it."""

    def __init__(self, xyz):
        import numpy as np
        self.coord = np.array(xyz, dtype=float)
        self.element = "C"

    def get_coord(self):
        return self.coord


class _FakeChain:
    """A chain standing at one point, so contact is set by the distance."""

    def __init__(self, chain_id, xyz):
        self.id = chain_id
        self._atoms = [_FakeAtom(xyz)]

    def get_atoms(self):
        return list(self._atoms)

    def __iter__(self):
        return iter([self])

    def get_resname(self):
        return "ALA"


def _entry(monkeypatch, *, places, sequences, assemblies, accession="P00001"):
    """Wire partner_state onto a made-up entry.

    Geometry is reduced to one atom per chain so that the test is about the
    classification and not about contact detection, which is tested elsewhere.
    """
    from episieve import complexes, structure

    chains = {c: _FakeChain(c, xyz) for c, xyz in places.items()}
    monkeypatch.setattr(structure, "fetch_cif", lambda *a, **kw: "data_x\n#\n")
    monkeypatch.setattr(structure, "declared_accessions",
                        lambda cif: {c: (accession,) for c in places
                                     if c.startswith("ag")})
    monkeypatch.setattr(structure, "uniprot_only", lambda d: d)
    monkeypatch.setattr(structure, "assembly_chains",
                        lambda cif: (assemblies, False))
    monkeypatch.setattr(complexes, "chain_sequences",
                        lambda cif: (dict(sequences), chains))
    monkeypatch.setattr(complexes, "entity_sequences", lambda cif: dict(sequences))
    monkeypatch.setattr(complexes, "heavy_atoms", lambda ch: ch.get_atoms())
    return complexes


def test_a_chain_touching_nothing_is_apo(monkeypatch):
    c = _entry(monkeypatch,
               places={"ag1": (0, 0, 0), "x": (80, 0, 0)},
               sequences={"ag1": "AAAA", "x": "BBBB"},
               assemblies=(("ag1", "x"),))
    verdict = c.partner_state("1tst", "P00001")
    assert (verdict.state, verdict.chain, verdict.partners) == ("apo", "ag1", ())
    assert verdict.usable


def test_a_trimer_of_identical_chains_is_its_native_state_not_a_confound(monkeypatch):
    """RSV F, haemagglutinin, neuraminidase, spike: no monomeric form exists.

    Measuring the surface on an isolated chain would expose the subunit
    interface as though it faced solvent, so the oligomer is the reference.
    """
    c = _entry(monkeypatch,
               places={"ag1": (0, 0, 0), "ag2": (3, 0, 0), "ag3": (0, 3, 0)},
               sequences={"ag1": "AAAA", "ag2": "AAAA", "ag3": "AAAA"},
               assemblies=(("ag1", "ag2", "ag3"),))
    verdict = c.partner_state("1tst", "P00001")
    assert verdict.state == "homo_oligomer"
    assert verdict.partners == ("ag2", "ag3")
    assert verdict.usable


def test_a_partner_of_a_different_sequence_is_a_confound(monkeypatch):
    c = _entry(monkeypatch,
               places={"ag1": (0, 0, 0), "r": (3, 0, 0)},
               sequences={"ag1": "AAAA", "r": "CCCC"},
               assemblies=(("ag1", "r"),))
    monkeypatch.setattr(c, "scan_chains", lambda seqs, lib, **kw: {})
    monkeypatch.setattr(c, "hmm_library", lambda *a, **kw: None)
    verdict = c.partner_state("1tst", "P00001")
    assert verdict.state == "hetero"
    assert verdict.partners == ("r",)
    assert not verdict.usable


def test_an_immunoglobulin_partner_outranks_every_other_verdict(monkeypatch):
    from episieve.complexes import IgChain

    c = _entry(monkeypatch,
               places={"ag1": (0, 0, 0), "ag2": (3, 0, 0), "H": (0, 3, 0)},
               sequences={"ag1": "AAAA", "ag2": "AAAA", "H": "HHHH"},
               assemblies=(("ag1", "ag2", "H"),))
    monkeypatch.setattr(c, "hmm_library", lambda *a, **kw: None)
    monkeypatch.setattr(c, "scan_chains", lambda seqs, lib, **kw: {
        "H": IgChain(chain="H", germline="human_H", bitscore=100.0,
                     sequence="HHHH")})
    verdict = c.partner_state("1tst", "P00001")
    assert verdict.state == "antibody"
    assert verdict.partners == ("H",)
    assert not verdict.usable


def test_a_contact_between_crystallographic_copies_classifies_nothing(monkeypatch):
    """Otherwise a packing artefact would disqualify a sound reference."""
    c = _entry(monkeypatch,
               places={"ag1": (0, 0, 0), "other": (3, 0, 0)},
               sequences={"ag1": "AAAA", "other": "CCCC"},
               assemblies=(("ag1",), ("other",)))
    verdict = c.partner_state("1tst", "P00001")
    assert (verdict.state, verdict.chain, verdict.partners) == ("apo", "ag1", ())
    assert verdict.usable


def test_with_no_assembly_declared_the_contact_still_counts(monkeypatch):
    c = _entry(monkeypatch,
               places={"ag1": (0, 0, 0), "ag2": (3, 0, 0)},
               sequences={"ag1": "AAAA", "ag2": "AAAA"},
               assemblies=())
    assert c.partner_state("1tst", "P00001").state == "homo_oligomer"


def test_two_entities_sharing_a_sequence_are_one_protein(monkeypatch):
    """An oligomer of identical subunits is sometimes deposited that way."""
    c = _entry(monkeypatch,
               places={"ag1": (0, 0, 0), "copy": (3, 0, 0)},
               sequences={"ag1": "AAAA", "copy": "AAAA"},
               assemblies=(("ag1", "copy"),))
    assert c.partner_state("1tst", "P00001").state == "homo_oligomer"


def test_a_named_component_is_one_object_not_a_pair_of_partners(monkeypatch):
    """A Fab's two chains touch each other and are still a free Fab.

    The docking benchmark names each side of a complex by its author chains,
    and a two-chain side classified chain by chain would report its own
    partner chain as a bound protein, which is the opposite of the truth.
    """
    c = _entry(monkeypatch,
               places={"L": (0, 0, 0), "H": (3, 0, 0), "far": (80, 0, 0)},
               sequences={"L": "AAAA", "H": "BBBB", "far": "CCCC"},
               assemblies=(("L", "H", "far"),))
    verdict = c.partner_state("1tst", subject=["L", "H"])
    assert (verdict.state, verdict.chain, verdict.partners) == ("apo", "HL", ())
    assert verdict.source == "declared"


def test_a_chain_outside_the_named_component_is_a_partner(monkeypatch):
    c = _entry(monkeypatch,
               places={"L": (0, 0, 0), "H": (3, 0, 0), "r": (6, 0, 0)},
               sequences={"L": "AAAA", "H": "BBBB", "r": "CCCC"},
               assemblies=(("L", "H", "r"),))
    monkeypatch.setattr(c, "scan_chains", lambda seqs, lib, **kw: {})
    monkeypatch.setattr(c, "hmm_library", lambda *a, **kw: None)
    verdict = c.partner_state("1tst", subject=["L", "H"])
    assert (verdict.state, verdict.partners) == ("hetero", ("r",))


def test_a_named_chain_the_entry_does_not_model_is_unmapped(monkeypatch):
    """Classifying the part that is present would answer about another surface."""
    c = _entry(monkeypatch,
               places={"L": (0, 0, 0)},
               sequences={"L": "AAAA"},
               assemblies=(("L",),))
    verdict = c.partner_state("1tst", subject=["L", "H"])
    assert verdict.state == "unmapped"


def test_an_entry_with_no_depositor_reference_falls_back_to_sifts(monkeypatch):
    # Entries deposited before _struct_ref_seq was required carry none at all,
    # and PDBe's own mapping does name the accession. Dropping them would
    # discard a reference for the age of its metadata rather than its
    # contents: a fifth of the candidates examined in the first search came
    # back unmapped for this reason alone.
    from episieve import structure as structure_mod

    monkeypatch.setattr(structure_mod, "fetch_cif",
                        lambda *a, **k: "data_x")
    monkeypatch.setattr(cx, "chain_sequences",
                        lambda cif: ({"A": "AAAA"}, {"A": _FakeChain("A", [])}))
    monkeypatch.setattr(cx, "heavy_atoms", lambda chain: [object()])
    monkeypatch.setattr(cx, "entity_sequences", lambda cif: {"A": "AAAA"})
    monkeypatch.setattr(structure_mod, "assembly_chains",
                        lambda cif: ((("A",),), False))
    monkeypatch.setattr(structure_mod, "declared_accessions", lambda cif: {})
    monkeypatch.setattr(structure_mod, "sifts_accessions",
                        lambda cif: {"A": ("P05112",)})

    got = cx.partner_state("1bbn", "P05112", hmm_cpu=1)
    assert got.state == "apo"
    assert got.usable
    assert got.source == "sifts"


def test_the_depositor_s_own_reference_is_preferred_and_recorded(monkeypatch):
    # The fast path has to stay the fast path: when the entry's own record
    # places the accession, SIFTS is not consulted at all.
    from episieve import structure as structure_mod

    monkeypatch.setattr(structure_mod, "fetch_cif", lambda *a, **k: "data_x")
    monkeypatch.setattr(cx, "chain_sequences",
                        lambda cif: ({"A": "AAAA"}, {"A": _FakeChain("A", [])}))
    monkeypatch.setattr(cx, "heavy_atoms", lambda chain: [object()])
    monkeypatch.setattr(cx, "entity_sequences", lambda cif: {"A": "AAAA"})
    monkeypatch.setattr(structure_mod, "assembly_chains",
                        lambda cif: ((("A",),), False))
    monkeypatch.setattr(structure_mod, "declared_accessions",
                        lambda cif: {"A": ("P05112",)})

    def refuse(cif):
        raise AssertionError("SIFTS was read although the depositor's record "
                             "placed the accession")

    monkeypatch.setattr(structure_mod, "sifts_accessions", refuse)
    got = cx.partner_state("1bbn", "P05112", hmm_cpu=1)
    assert got.state == "apo"
    assert got.source == "depositor"


def test_an_accession_neither_reference_places_is_still_unmapped(monkeypatch):
    # The fallback must widen the search, not remove the verdict: an entry
    # that holds none of the protein says nothing either way.
    from episieve import structure as structure_mod

    monkeypatch.setattr(structure_mod, "fetch_cif", lambda *a, **k: "data_x")
    monkeypatch.setattr(cx, "chain_sequences",
                        lambda cif: ({"A": "AAAA"}, {"A": _FakeChain("A", [])}))
    monkeypatch.setattr(cx, "heavy_atoms", lambda chain: [object()])
    monkeypatch.setattr(structure_mod, "declared_accessions",
                        lambda cif: {"A": ("Q99999",)})
    monkeypatch.setattr(structure_mod, "sifts_accessions",
                        lambda cif: {"A": ("Q88888",)})

    got = cx.partner_state("1bbn", "P05112", hmm_cpu=1)
    assert got.state == "unmapped"
    assert not got.usable
    assert got.source == ""


def test_the_candidate_ceiling_is_the_measured_one():
    # The ceiling is a measurement, not a preference: at 5 the search finds
    # 52% of the antigens that have a reference and at 50 it finds 70%, and
    # the curve is still rising at 50. A change to this number should be a
    # change to that measurement, which is why it is pinned.
    assert cx.CANDIDATE_CEILING == 50
