# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""A prediction has to arrive labelled, gated and in the right frame.

This tier is the one place in the pipeline where the coordinates are not an
experiment, so three things it could get wrong without looking broken are
tested here: letting a low-confidence residue contribute a number, placing
the model's residues at the wrong reference positions, and reaching the
network when a run was told not to.

Every test runs offline against a cached fixture, which is also the test of
the cache: a run that was reproducible with coordinates has to stay
reproducible without them.
"""
import json
import math

import numpy as np
import pytest

from episieve import predicted, structure as st

pytest.importorskip("Bio", reason="Biopython is needed for the surface")

# Sixty residues, because a model has to place at least fifty on the
# reference to be used at all -- the floor a deposited entry clears.
SEQ = ("MKAILVVLLYTFATANADTLCIGYHANNSTDTVDTVLEKNVTVTHSVNLLEDKHNGKLCK"
       )
assert len(SEQ) == 60


ONE_TO_THREE = {v: k for k, v in st.THREE_TO_ONE.items()}


def _cif(plddt, *, sequence=None, chain="A", start=1, spacing=3.8, only=None):
    """An AlphaFold-shaped mmCIF: one chain, pLDDT in the B-factor column.

    Deliberately carries no SIFTS cross-reference block, because a predicted
    model has none; that absence is what the explicit mapping exists for.
    ``only`` writes out just those 1-based positions, each keeping the
    coordinates it would have had, so a residue can be removed from a model
    without the rest of the chain closing up behind it. Residues are numbered
    1 to N, which is what the database writes whatever ``uniprotStart`` says.
    """
    seq = sequence if sequence is not None else SEQ[:len(plddt)]
    atoms = []
    for i, b in enumerate(plddt, start=1):
        if only is not None and i not in only:
            continue
        # The residue identities are the sequence's, not a filler: the map is
        # derived from the sequence the coordinates carry, so a fixture of
        # sixty alanines would not be the model it claims to be.
        name = ONE_TO_THREE[seq[i - 1]]
        num = i
        atoms.append(
            f"ATOM {i} C CA . {name} {chain} 1 {num} ? "
            f"{i * spacing:.3f} 0.000 0.000 1.00 {b:.2f} ? "
            f"{chain} {num} {name} CA 1")
    return (
        "data_AF\n"
        "loop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n"
        "_atom_site.pdbx_formal_charge\n_atom_site.auth_asym_id\n"
        "_atom_site.auth_seq_id\n_atom_site.auth_comp_id\n"
        "_atom_site.auth_atom_id\n_atom_site.pdbx_PDB_model_num\n"
        + "\n".join(atoms) + "\n#\n")


def _payload(sequence=SEQ, *, acc="P00001", mean=85.0, entry=None, chain="A",
             start=1, version=4):
    """The database's answer, in the schema the API serves now."""
    return [{
        "entryId": entry or f"AF-{acc}-F1",
        "uniprotAccession": acc,
        "uniprotSequence": sequence,
        "uniprotStart": start,
        "uniprotEnd": start + len(sequence) - 1,
        "chainId": chain,
        "globalMetricValue": mean,
        "latestVersion": version,
        "toolUsed": "ColabFold v1.6.2 / AlphaFold-PTM",
        "isComplex": False,
        "cifUrl": f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v4.cif",
        "pdbUrl": f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v4.pdb",
        "fractionPlddtVeryLow": 0.1, "fractionPlddtLow": 0.1,
        "fractionPlddtConfident": 0.4, "fractionPlddtVeryHigh": 0.4,
    }]


def _cache(tmp_path, plddt, *, sequence=SEQ, acc="P00001", mean=85.0,
           chain="A", start=1):
    """Lay down the two cache files a run needs, so no request is made."""
    payload = _payload(sequence, acc=acc, mean=mean, chain=chain, start=start)
    (tmp_path / f"alphafold_{acc}.json").write_text(json.dumps(payload))
    entry = payload[0]["entryId"]
    (tmp_path / f"{entry}_v{payload[0]['latestVersion']}.cif").write_text(
        _cif(plddt, sequence=sequence, chain=chain))
    return tmp_path


# --------------------------------------------------------------------------
# The confidence gate.
# --------------------------------------------------------------------------

def test_residues_below_the_floor_carry_no_number(tmp_path):
    plddt = [95.0] * 55 + [40.0] * 5
    cache = _cache(tmp_path, plddt)
    tr = predicted.track("P00001", SEQ, cache_dir=cache, allow_network=False)
    assert tr.modelled[:55].all()
    assert not tr.modelled[55:].any()
    assert np.isnan(tr.rsa[55:]).all()
    assert np.isnan(tr.protrusion[55:]).all()
    assert not np.isnan(tr.rsa[:55]).any()


def test_the_gate_is_applied_after_the_surface_so_weak_atoms_still_occlude(tmp_path):
    """A low-confidence neighbour is still there in the model that was built.

    Dropping its atoms before the surface calculation would report the
    residues around it as more exposed than the model says they are, so the
    gate marks a residue unusable without deleting it from the geometry.
    """
    plddt = [95.0, 40.0, 40.0] + [95.0] * 57
    gated = predicted.track("P00001", SEQ, allow_network=False,
                            cache_dir=_cache(tmp_path, plddt))
    # The same model with the weak residues never built at all, every other
    # residue left exactly where it was.
    keep = {i for i, p in enumerate(plddt, start=1) if p >= 70.0}
    rec = st.StructureRecord(pdb_id="x", uniprot="P00001", title="t",
                             method="predicted model", resolution=None,
                             conformation="unknown")
    thinned = st.compute_tracks(
        _cif(plddt, only=keep), "P00001", len(SEQ), record=rec,
        mapping={("A", str(i)): i for i in keep})
    assert gated.modelled[0] and thinned.modelled[0]
    assert gated.rsa[0] < thinned.rsa[0] - 1e-6


def test_a_model_that_is_mostly_low_confidence_is_refused_whole(tmp_path):
    cache = _cache(tmp_path, [30.0] * 60, mean=42.0)
    with pytest.raises(predicted.PredictionUnavailable) as exc:
        predicted.track("P00001", SEQ, cache_dir=cache, allow_network=False)
    assert "42.0" in str(exc.value)
    assert "no well-defined surface" in str(exc.value)


def test_a_model_with_no_residue_above_the_floor_is_refused(tmp_path):
    """The mean can clear the floor while no single residue does."""
    cache = _cache(tmp_path, [69.0] * 60, mean=85.0)
    with pytest.raises(predicted.PredictionUnavailable) as exc:
        predicted.track("P00001", SEQ, cache_dir=cache, allow_network=False)
    assert "reaches pLDDT 70" in str(exc.value)


def test_the_floor_is_a_setting_not_a_constant(tmp_path):
    cache = _cache(tmp_path, [95.0] * 30 + [75.0] * 30)
    strict = predicted.track("P00001", SEQ, cache_dir=cache,
                             allow_network=False, min_plddt=80.0)
    assert int(strict.modelled.sum()) == 30
    loose = predicted.track("P00001", SEQ, cache_dir=cache,
                            allow_network=False, min_plddt=70.0)
    assert int(loose.modelled.sum()) == 60


# --------------------------------------------------------------------------
# The reference frame.
# --------------------------------------------------------------------------

def test_a_model_matching_the_reference_is_placed_position_for_position(tmp_path):
    cache = _cache(tmp_path, [95.0] * 60)
    tr = predicted.track("P00001", SEQ, cache_dir=cache, allow_network=False)
    assert tr.record.coverage == (1, 60)
    assert len(tr.rsa) == len(SEQ)


def test_a_model_of_a_different_isolate_is_aligned_onto_the_reference(tmp_path):
    """The entry's sequence is not always the RefSeq reference.

    Here the reference carries five extra residues at the N-terminus, so a
    model placed position-for-position would be shifted by five. The
    alignment the other structural tiers use has to carry it instead.
    """
    reference = "GGGGG" + SEQ
    cache = _cache(tmp_path, [95.0] * 60)
    tr = predicted.track("P00001", reference, cache_dir=cache,
                         allow_network=False)
    assert len(tr.rsa) == len(reference)
    assert not tr.modelled[:5].any()
    assert tr.modelled[5:].all()


def test_a_fragment_model_is_placed_by_its_sequence_not_its_stated_start(tmp_path):
    """The database numbers a fragment's residues from 1, not from uniprotStart.

    The human rhinovirus A polyprotein entry is the live case: the metadata
    says the model begins at UniProt residue 1501 and the mmCIF numbers the
    same residues 1 to 21. Computing the map from uniprotStart put every
    residue at a key the file does not contain, and the model was discarded
    as unmappable with no sign that the numbering was the reason.
    """
    cache = _cache(tmp_path, [95.0] * 60, start=1501)
    reference = "C" * 300 + SEQ + "W" * 100
    tr = predicted.track("P00001", reference, cache_dir=cache,
                         allow_network=False)
    assert tr.modelled[300:360].all()
    assert not tr.modelled[:300].any()
    assert not tr.modelled[360:].any()
    assert tr.record.coverage == (301, 360)


# --------------------------------------------------------------------------
# What the record says it is.
# --------------------------------------------------------------------------

def test_the_record_calls_itself_predicted_everywhere_it_can_be_read(tmp_path):
    cache = _cache(tmp_path, [95.0] * 58 + [40.0] * 2)
    tr = predicted.track("P00001", SEQ, cache_dir=cache, allow_network=False,
                         expected_chains=3)
    rec = tr.record
    assert rec.tier == "predicted"
    assert rec.predicted is not None
    text = rec.describe()
    assert "PREDICTED MODEL, not an experiment" in text
    # The single chain against the stated assembly, in the same words a
    # deposited entry short of its assembly gets.
    assert "of a stated 3" in text
    assert "pLDDT >= 70" in text
    assert st.summary(tr).startswith("AF-P00001-F1")
    # Resolution and conformational state are not invented for it.
    assert rec.resolution is None
    assert rec.conformation == "unknown"


def test_the_mean_confidence_is_reported_over_the_residues_actually_used(tmp_path):
    cache = _cache(tmp_path, [90.0] * 55 + [10.0] * 5)
    tr = predicted.track("P00001", SEQ, cache_dir=cache, allow_network=False)
    assert math.isclose(tr.record.mean_plddt, 90.0, abs_tol=1e-6)
    assert tr.record.min_plddt == 70.0
    assert tr.record.n_modelled == 55


# --------------------------------------------------------------------------
# The network.
# --------------------------------------------------------------------------

def test_an_offline_run_with_no_cache_is_refused_and_says_why(tmp_path):
    with pytest.raises(predicted.PredictionUnavailable) as exc:
        predicted.metadata("P99999", cache_dir=tmp_path,
                           allow_network=False)
    assert "network is refused" in str(exc.value)


def test_a_cached_metadata_answer_is_parsed_in_the_schema_served_now(tmp_path):
    cache = _cache(tmp_path, [95.0] * 60)
    pred = predicted.metadata("P00001", cache_dir=cache, allow_network=False)
    assert pred.entry_id == "AF-P00001-F1"
    assert pred.version == 4
    assert pred.chain_id == "A"
    assert pred.tool.startswith("ColabFold")
    assert math.isclose(pred.global_plddt, 85.0)
    assert pred.sequence == SEQ
    # The confidence histogram the database publishes is kept, not discarded:
    # a reader asking how much of a model is low confidence should not have
    # to fetch the coordinates to find out.
    assert set(pred.fractions) == {
        "fractionPlddtVeryLow", "fractionPlddtLow",
        "fractionPlddtConfident", "fractionPlddtVeryHigh"}
    assert math.isclose(sum(pred.fractions.values()), 1.0, abs_tol=1e-9)


def test_a_truncated_cache_file_is_not_trusted(tmp_path):
    cache = tmp_path
    (cache / "alphafold_P00001.json").write_text('[{"entryId": "AF-P00001-F1"')
    with pytest.raises(predicted.PredictionUnavailable):
        predicted.metadata("P00001", cache_dir=cache, allow_network=False)


def test_an_empty_answer_is_a_missing_model_not_a_crash(tmp_path):
    cache = tmp_path
    (cache / "alphafold_P00001.json").write_text("[]" + " " * 40)
    with pytest.raises(predicted.PredictionUnavailable) as exc:
        predicted.metadata("P00001", cache_dir=cache, allow_network=False)
    assert "no predicted model" in str(exc.value)


def test_a_model_too_short_to_be_a_surface_is_refused(tmp_path):
    """Fifty residues is the floor a deposited entry clears, and a fragment
    model has to clear it too: 21 residues of a 2164-residue polyprotein is
    not a surface, whatever its confidence."""
    short = SEQ[:21]
    cache = _cache(tmp_path, [95.0] * 21, sequence=short)
    with pytest.raises(predicted.PredictionUnavailable) as exc:
        predicted.track("P00001", SEQ + "W" * 300, cache_dir=cache,
                        allow_network=False)
    assert "places only 21 residue(s)" in str(exc.value)


def test_a_model_of_a_different_protein_is_refused_on_identity(tmp_path):
    """The accession is the antigen's own, so a low identity means the entry
    annotates something far enough away that its coordinates are not the
    antigen's. The homologue tier refuses a template on the same grounds."""
    cache = _cache(tmp_path, [95.0] * 60)
    other = "W" * 60
    with pytest.raises(predicted.PredictionUnavailable) as exc:
        predicted.track("P00001", other, cache_dir=cache, allow_network=False)
    assert "identical to the reference" in str(exc.value)
    assert "below the floor of 60%" in str(exc.value)
