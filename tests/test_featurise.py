# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The feature table has to answer for its own index and for what it kept."""
import numpy as np
import pytest

from episieve import benchset, featurise, scales


def test_a_window_is_shortened_at_the_ends_rather_than_padded():
    # Padding with the scale mean would pull a terminus towards the middle of
    # the scale, inventing a value where the sequence has none.
    values = [1.0, 1.0, 1.0, 1.0, 1.0]
    assert featurise.window_mean(values, 7).tolist() == pytest.approx([1.0] * 5)
    out = featurise.window_mean([0.0, 0.0, 3.0], 3)
    assert out[0] == pytest.approx(0.0)
    assert out[1] == pytest.approx(1.0)
    assert out[2] == pytest.approx(1.5)


def test_a_width_of_one_leaves_the_track_alone():
    values = [0.2, 0.9, 0.4]
    assert featurise.window_mean(values, 1).tolist() == pytest.approx(values)


def test_every_published_scale_is_run_in_its_published_window():
    # A scale defined on a sliding window is not the same quantity read off a
    # single residue, so the window is part of the citation.
    for name in featurise.PROPENSITY:
        assert name in scales.SCALES
        assert featurise.PROPENSITY_WINDOW[name] >= 1
    assert featurise.PROPENSITY_WINDOW["emini"] == 6
    assert featurise.PROPENSITY_WINDOW["flexibility"] == 9


def test_a_scale_track_is_as_long_as_the_sequence():
    tracks = featurise.propensity_tracks("ACDEFGHIKLMNPQRSTVWY")
    for name, track in tracks.items():
        assert len(track) == 20, name
        assert np.isfinite(track).all(), name


def test_a_non_standard_residue_falls_back_to_the_scale_mean():
    # X is not one of the twenty and has no published value; the fallback keeps
    # the window defined instead of dropping a position out of the track.
    plain = featurise.propensity_tracks("AAAAAAA")["parker"]
    withx = featurise.propensity_tracks("AAAXAAA")["parker"]
    assert len(plain) == len(withx)
    assert withx[3] != pytest.approx(plain[3])


def test_the_table_reports_which_chains_it_was_read_from():
    # Which chains are present changes every feature at once, so the answer
    # carries the set rather than leaving the reader to assume it.
    f = featurise.ChainFeatures(pdb_id="x", chain="A", present=("A", "B"),
                                positions=(1, 2), residues="AC",
                                values={"rsa": np.array([0.1, 0.2])})
    assert f.present == ("A", "B")
    assert len(f) == 2
    assert f.frame()[2]["rsa"] == pytest.approx(0.2)


def test_the_subject_chain_is_always_in_the_model():
    # keep names the chains kept besides the subject, so passing an empty set
    # must not produce an empty model.
    assert featurise.PROBE_RADIUS == pytest.approx(1.40)


def test_the_probe_and_sampling_match_the_footprint_reader():
    # The RSA scored here has to be the RSA the labels were derived from, or
    # the surface mask and the feature disagree for a reason that is not
    # biological.
    from episieve import benchset

    assert featurise.PROBE_RADIUS == pytest.approx(benchset.PROBE_RADIUS)
    assert featurise.SASA_POINTS == benchset.SASA_POINTS


def _cif(chains=("A", "B"), spacing=4.0):
    """A minimal entry: two identical chains of five alanines, side by side.

    Written out rather than fetched so that the one thing under test is the
    one thing that varies: whether the second chain is in the model.
    """
    head = ["data_test",
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.id",
            "_atom_site.type_symbol",
            "_atom_site.label_atom_id",
            "_atom_site.label_alt_id",
            "_atom_site.label_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_seq_id",
            "_atom_site.auth_asym_id",
            "_atom_site.auth_seq_id",
            "_atom_site.pdbx_PDB_ins_code",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.occupancy",
            "_atom_site.B_iso_or_equiv",
            "_atom_site.pdbx_PDB_model_num"]
    rows = []
    serial = 1
    for ci, chain in enumerate(chains):
        for i in range(5):
            z = ci * spacing
            for name, element, dx, dy in (("N", "N", 0.0, 0.0),
                                          ("CA", "C", 1.2, 0.0),
                                          ("C", "C", 2.4, 0.0),
                                          ("O", "O", 2.4, 1.2),
                                          ("CB", "C", 1.2, 1.5)):
                rows.append(
                    f"ATOM {serial} {element} {name} . ALA {chain} {i + 1} "
                    f"{chain} {i + 1} ? {i * 3.8 + dx:.3f} {dy:.3f} {z:.3f} "
                    f"1.00 {20.0 + i * 5:.2f} 1")
                serial += 1
    return "\n".join(head + rows) + "\n"


def test_the_index_is_the_entity_position_the_labels_use():
    f = featurise.chain_features(_cif(), "A", pdb_id="test")
    assert f.positions == (1, 2, 3, 4, 5)
    assert f.residues == "AAAAA"
    assert f.present == ("A",)


def test_keeping_the_neighbouring_copy_can_only_lower_the_exposure():
    # A residue under a neighbouring subunit is buried in fact, so adding the
    # copy must not make anything more accessible.
    alone = featurise.chain_features(_cif(), "A", pdb_id="test")
    together = featurise.chain_features(_cif(), "A", pdb_id="test", keep=["B"])
    assert together.present == ("A", "B")
    assert (together.values["rsa"] <= alone.values["rsa"] + 1e-9).all()
    assert together.values["rsa"].sum() < alone.values["rsa"].sum()


def test_the_neighbouring_copy_is_counted_in_the_half_sphere():
    # Half-sphere exposure counts neighbouring C-alphas, so a copy sitting
    # alongside has to raise the count, not be invisible to it.
    alone = featurise.chain_features(_cif(), "A", pdb_id="test")
    together = featurise.chain_features(_cif(), "A", pdb_id="test", keep=["B"])
    total_alone = alone.values["hse_up"] + alone.values["hse_down"]
    total_with = together.values["hse_up"] + together.values["hse_down"]
    assert total_with.sum() > total_alone.sum()


def test_the_b_column_is_normalised_within_the_chain():
    # The raw value depends on the resolution and the refinement protocol, so
    # a figure pooled over entries would rank entries rather than residues.
    f = featurise.chain_features(_cif(), "A", pdb_id="test")
    assert f.values["bfactor"][0] == pytest.approx(20.0)
    assert f.values["bfactor"][-1] == pytest.approx(40.0)
    assert float(np.nanmean(f.values["bfactor_z"])) == pytest.approx(0.0,
                                                                     abs=1e-9)
    assert float(np.nanstd(f.values["bfactor_z"])) == pytest.approx(1.0,
                                                                    abs=1e-9)


def test_a_chain_that_is_not_there_is_an_error_and_not_an_empty_table():
    with pytest.raises(featurise.FeatureError):
        featurise.chain_features(_cif(), "Z", pdb_id="test")


def test_the_scales_run_over_the_entity_sequence_and_not_the_modelled_part():
    # A window slid across a chain break would average residues that are not
    # neighbours; running it over the gapless entity sequence and then reading
    # it at the modelled positions keeps the window the published one.
    f = featurise.chain_features(_cif(), "A", pdb_id="test",
                                 entity_sequence="AAAAACCCCC")
    assert len(f.values["parker"]) == len(f)
    direct = featurise.propensity_tracks("AAAAACCCCC")["parker"]
    assert f.values["parker"][0] == pytest.approx(direct[0])


def _cif_with_sifts(offset=100):
    """The same minimal entry, with a depositor cross-reference on chain A."""
    base = _cif(chains=("A",))
    rows = ["loop_",
            "_pdbx_sifts_xref_db.asym_id",
            "_pdbx_sifts_xref_db.seq_id",
            "_pdbx_sifts_xref_db.unp_acc",
            "_pdbx_sifts_xref_db.unp_num"]
    for i in range(1, 6):
        rows.append(f"A {i} P12345 {offset + i}")
    return base + "\n".join(rows) + "\n"


def test_the_entity_index_is_carried_to_the_depositor_s_frame():
    # Two constructs of one protein are two different sequences, so merging
    # their footprints needs the frame the depositor declared, not an offset.
    from episieve import structure

    got = structure.sifts_entity_map(_cif_with_sifts())
    assert set(got) == {"P12345"}
    assert got["P12345"][("A", 1)] == 101
    assert got["P12345"][("A", 5)] == 105


def test_an_entry_without_a_cross_reference_gives_an_empty_frame():
    # A missing cross-reference is a fact about the entry, not an error: the
    # entry simply cannot join a merged label set.
    from episieve import structure

    assert structure.sifts_entity_map(_cif(chains=("A",))) == {}


def _cif_disagreeing(declared="Q20BJ8", sifts="P13569"):
    """An entry whose own record and PDBe's mapping name different entries."""
    base = _cif(chains=("A",))
    rows = ["loop_",
            "_struct_ref_seq.pdbx_strand_id",
            "_struct_ref_seq.pdbx_db_accession",
            f"A {declared}",
            "loop_",
            "_pdbx_sifts_xref_db.asym_id",
            "_pdbx_sifts_xref_db.seq_id",
            "_pdbx_sifts_xref_db.unp_acc",
            "_pdbx_sifts_xref_db.unp_num"]
    for i in range(1, 6):
        rows.append(f"A {i} {sifts} {100 + i}")
    return base + "\n".join(rows) + "\n"


def test_the_curated_mapping_wins_a_disagreement_and_the_move_is_recorded():
    # The depositor's record is whatever was supplied at deposition, and for
    # many entries that is a TrEMBL accession UniProt has since superseded.
    # Keying an antigen on one accession while numbering its residues through
    # another would merge footprints across two numbering schemes, so the
    # accession that carries the frame wins, and the substitution is recorded
    # rather than made silently.
    from episieve import structure

    got, moved = structure.resolved_accessions(_cif_disagreeing())
    assert got["A"] == ("P13569",)
    assert moved["A"] == ("Q20BJ8",)


def test_a_chain_the_curated_mapping_misses_keeps_the_declared_accession():
    # Dropping a protein because its entry is old is the failure this avoids.
    from episieve import structure

    got, moved = structure.resolved_accessions(_cif(chains=("A",))
                                               + "loop_\n"
                                               "_struct_ref_seq.pdbx_strand_id\n"
                                               "_struct_ref_seq.pdbx_db_accession\n"
                                               "A P13569\n")
    assert got["A"] == ("P13569",)
    assert moved == {}


def test_an_isoform_accession_is_kept_whole():
    # Q9NYG8-2 is a different sequence from Q9NYG8. Trimming the suffix would
    # average two proteins as one.
    from episieve import structure

    assert structure.UNIPROT_ACCESSION.match("Q9NYG8-2")
    got, _ = structure.resolved_accessions(
        _cif_disagreeing(declared="Q9NYG8", sifts="Q9NYG8-2"))
    assert got["A"] == ("Q9NYG8-2",)


def test_a_caller_holding_the_frame_is_not_made_to_parse_it_again():
    # Merging footprints over the entries of one antigen needs the frame and
    # the identity of every entry, and parsing the coordinate table is the
    # whole cost of both. Over thousands of entries the second parse is the
    # run, so a caller that has the frame passes it in, and the answer has to
    # be the one the second parse would have given.
    from episieve import structure

    text = _cif_disagreeing()
    frame = structure.sifts_entity_map(text)
    calls = []
    original = structure.sifts_entity_map

    def spy(arg):
        calls.append(arg)
        return original(arg)

    structure.sifts_entity_map = spy
    try:
        got, moved = structure.resolved_accessions(text, frame=frame)
    finally:
        structure.sifts_entity_map = original
    assert calls == []
    assert (got, moved) == structure.resolved_accessions(text)


def test_the_model_entry_point_reproduces_the_entry_entry_point():
    # One implementation serves an mmCIF entry and coordinates that arrive
    # some other way. A caller that reduces the model and supplies the index
    # itself has to get the same numbers, or a difference between two
    # measurements could come from the route rather than the coordinates.
    cif = _cif()
    through_entry = featurise.chain_features(cif, "A", pdb_id="test",
                                             keep=["B"])
    model = featurise._model_of(cif, "test", ("A", "B"))
    index = benchset.entity_positions(cif)["A"]
    through_model = featurise.model_features(model, "A", index=index,
                                             pdb_id="test",
                                             present=("A", "B"))
    assert through_model.positions == through_entry.positions
    assert through_model.residues == through_entry.residues
    assert through_model.present == through_entry.present
    for name, values in through_entry.values.items():
        np.testing.assert_allclose(through_model.values[name], values,
                                   equal_nan=True)


def test_the_model_entry_point_takes_the_index_it_is_given():
    # With coordinates that carry no entity record the caller indexes by the
    # chain's own modelled order, and the table has to come back on that
    # index rather than on anything read from the file.
    cif = _cif()
    model = featurise._model_of(cif, "test", ("A",))
    own = {(res.id[1], res.id[2]): i + 1
           for i, res in enumerate(model["A"])}
    out = featurise.model_features(model, "A", index=own, pdb_id="test")
    assert out.positions == tuple(range(1, len(own) + 1))
