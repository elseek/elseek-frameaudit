# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""A tier that did not run has to be said out loud.

Every warning in the loud set means a whole stage of the analysis was skipped,
which changes which peptides are reported rather than how precisely they are
described. Recording that in a column of antigens.tsv is not telling anyone:
the console said "12 epitope(s), score 0.866" and nothing else, and the score
was 0.866 instead of 0.870 because exposure had fallen back to propensity.
"""
import pytest

from episieve import cli
from episieve.pipeline import _explain


# --------------------------------------------------------------------------
# A missing dependency names itself and the install that fixes it.
# --------------------------------------------------------------------------

def test_a_missing_module_is_reported_as_an_install_to_run():
    note = _explain(ModuleNotFoundError("No module named 'Bio'", name="Bio"))
    assert "biopython is not installed" in note
    assert "pip install biopython" in note


def test_the_distribution_name_is_used_not_the_import_name():
    """`pip install Bio` installs a different, unrelated package."""
    note = _explain(ModuleNotFoundError("No module named 'Bio.PDB'",
                                        name="Bio.PDB"))
    assert "pip install biopython" in note
    assert "pip install Bio`" not in note


def test_an_unknown_module_is_still_reported_by_name():
    note = _explain(ModuleNotFoundError("No module named 'zarr'", name="zarr"))
    assert "zarr is not installed" in note


def test_an_ordinary_failure_is_passed_through_unchanged():
    assert _explain(ValueError("no SIFTS mapping for chain B")) \
        == "no SIFTS mapping for chain B"


def test_an_empty_message_falls_back_to_the_exception_type():
    assert _explain(TimeoutError()) == "TimeoutError"


# --------------------------------------------------------------------------
# Which warnings reach the console.
# --------------------------------------------------------------------------

@pytest.mark.parametrize("note", [
    "no structure used (biopython is not installed; run `pip install biopython` and re-run)",
    "developability not screened (biopython is not installed; run `pip install biopython` and re-run)",
    "self-similarity not screened (the proteome could not be fetched)",
    "no conformational patch (no coordinates)",
    "glycan shielding from sequence only (no SIFTS mapping)",
    "curated topology was asked for and could not be read (P0DTC2: timed out)",
    "only 2 sequence(s); conservation is unreliable",
    # A predicted model is not a skipped tier: it is a tier of a different
    # kind. It is in the loud set because the kind of evidence behind the
    # ranking changed, which is the same reason the others are there.
    "no experimental structure for P03489 (no PDB entry maps to P03489); "
    "exposure is from a PREDICTED model, AF-0000000365760093 "
    "(ColabFold v1.5.2), which is a single chain and so reports assembly "
    "interfaces as exposed",
    "exposure is predicted, so glycan shielding is taken from sequence and "
    "no conformational patch is grown: both describe a surface, and a "
    "single-chain model does not have the assembled antigen's",
])
def test_a_skipped_tier_is_loud(note):
    assert cli._loud([note]) == [note]


@pytest.mark.parametrize("note", [
    "no temporal split (283/283 records carry a collection date, or one cohort is too small)",
    "topology from hydropathy heuristic, not curated annotation",
    "structure 9YWT holds 2 of the 3 chains UniProt states for this antigen",
])
def test_an_ordinary_caveat_stays_in_the_notes_column(note):
    """These describe a result, not a stage that was skipped. Printing every
    note would train a reader to ignore the ones that matter."""
    assert cli._loud([note]) == []


def test_the_progress_hook_prints_loud_warnings_to_stderr(capsys):
    from types import SimpleNamespace as NS
    payload = NS(summary=NS(n_epitopes=12, antigen_score=0.866),
                 warnings=["no structure used (biopython is not installed; "
                           "run `pip install biopython` and re-run)",
                           "no temporal split (one cohort is too small)"])
    cli._progress(quiet=False)("done", 1, 1, NS(key="sars2"),
                               NS(gene="S"), payload)
    out, err = capsys.readouterr()
    assert "12 epitope(s), score 0.866" in out
    assert "no structure used" in err
    assert "no temporal split" not in err


def test_quiet_prints_nothing(capsys):
    from types import SimpleNamespace as NS
    payload = NS(summary=NS(n_epitopes=12, antigen_score=0.866),
                 warnings=["no structure used (biopython is not installed)"])
    cli._progress(quiet=True)("done", 1, 1, NS(key="sars2"),
                              NS(gene="S"), payload)
    out, err = capsys.readouterr()
    assert out == "" and err == ""


def test_a_run_with_no_warnings_attribute_does_not_crash(capsys):
    from types import SimpleNamespace as NS
    payload = NS(summary=NS(n_epitopes=3, antigen_score=0.5))
    cli._progress(quiet=False)("done", 1, 1, NS(key="rsv"),
                               NS(gene="F"), payload)
    assert "3 epitope(s)" in capsys.readouterr().out


# --------------------------------------------------------------------------
# A caveat about a tier that did not end up being used is a false caveat.
# --------------------------------------------------------------------------

def test_a_renumbering_note_is_withheld_when_another_tier_supplied_exposure():
    """Two sentences about where exposure came from cannot both be true.

    The re-numbering check runs before the structural tier is known, because
    its result is an input to the direct lookup. A run that then falls back to
    a relative, or to a predicted model, used that relative's map and not the
    re-numbering, so the note has to wait for the tier rather than be written
    when the check is made.
    """
    import numpy as np
    from episieve import pipeline as pipe, structure as st  # noqa: F401

    ref = "ACDEFGHIKLMNPQRSTVWY" * 3
    own = st.Homology(template="P00001", identity=0.99, aligned=60,
                      offsets={i: i for i in range(1, 61)},
                      own_accession=True)
    relative = st.Homology(template="P00002", identity=0.9, aligned=60,
                           offsets={i: i for i in range(1, 61)})

    def record(homology=None, predicted=None):
        return st.StructureRecord(
            pdb_id="1abc", uniprot="P00001", title="t", method="X-ray",
            resolution=2.0, conformation="unknown", homology=homology,
            predicted=predicted, min_plddt=70.0, mean_plddt=88.0,
            model_plddt=80.0, n_modelled=60, coverage=(1, 60))

    def track(rec):
        return st.StructureTrack(record=rec, rsa=np.zeros(len(ref)),
                                 protrusion=np.zeros(len(ref)),
                                 bfactor=np.zeros(len(ref)),
                                 modelled=np.ones(len(ref), dtype=bool))

    assert pipe._renumbering_carried(track(record(own))) is True
    assert pipe._renumbering_carried(track(record(relative))) is False
    assert pipe._renumbering_carried(
        track(record(predicted="AF-P00001-F1 (AlphaFold)"))) is False
    assert pipe._renumbering_carried(track(record())) is False
