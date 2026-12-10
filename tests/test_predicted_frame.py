# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The design of the third coordinate frame, fixed before it is measured.

Nothing here reads a figure of that frame, because none exists yet. What is
pinned is the part of the design that a later result could be tempted to
move: the published band edges and the sentence they are quoted from, the
declaration of what the B-factor column of a predicted model holds, the
direction constant the subject is read with, and the constants the
population is cut by. Each of the four is checked against the code or the
publication rather than against a restatement of itself, so the document and
what runs cannot drift apart.

The last check is the one that matters most. The design says the direction
constant is not reversed for this frame; the test reads that constant out of
the package. If someone reverses it to rescue a sign, this fails.
"""
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episieve import predicted                                  # noqa: E402
from episieve.featscore import DIRECTION                        # noqa: E402

DESIGN = (ROOT / "docs" / "rescore_design.md").read_text()
HEADING = "## Addition: a third coordinate frame, predicted"
FLAT = " ".join(DESIGN.split())


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def section():
    return DESIGN[DESIGN.index(HEADING):]


def test_the_addition_is_one_section_at_the_end_and_adds_no_second_design():
    assert DESIGN.count(HEADING) == 1
    assert FLAT.endswith("with the count that were not.")
    assert "**This section is an addition.** Nothing above it is altered." \
        in section()
    # The two sections that were fixed before it are still above it.
    for earlier in ("## What is not permitted in this measurement",
                    "## Addition: what the gate before the measurement "
                    "established"):
        assert DESIGN.index(earlier) < DESIGN.index(HEADING)


def test_the_quantity_is_the_one_the_other_two_frames_are_reported_on():
    increment = load("feat_increment2", "analysis/feat/increment2.py")
    assert increment.BASE == "rsa"
    assert len(increment.EXTRAS) == 11
    assert "bfactor_z" in increment.EXTRAS
    said = " ".join(section().split())
    assert "Out-of-sample incremental AUC of `rsa + feature` over `rsa`" in said
    assert "its eleven `EXTRAS` over its `BASE`" in said
    assert "No index is added and no measure is redefined." in said


def test_both_comparisons_are_named_and_both_are_primary():
    said = " ".join(section().split())
    assert "**predicted against bound**, and **predicted against free**" in said
    assert "Both are primary." in said
    assert "the disagreement is the finding" in said


def test_the_population_is_cut_by_the_constants_the_pairing_already_uses():
    table = load("feat_freetable", "analysis/feat/freetable.py")
    assert (table.MIN_POSITIVE, table.MIN_NEGATIVE) == (5, 20)
    said = " ".join(section().split())
    assert ("at least 5 labelled and at least 20 unlabelled residues survive"
            in said)
    assert "`freetable.py`'s own `MIN_POSITIVE` and `MIN_NEGATIVE`" in said
    assert "The 389 antigens of the committed pairing" in said


def test_the_band_edges_are_quoted_from_the_database_publication():
    """The pLDDT bands are the database's own, and the quotation says so.

    The sentence is reproduced as the publication writes it, with the edges
    inclusive at the top of each band, so that a band cannot be re-cut later
    into a threshold of ours.
    """
    quoted = ("Residues with pLDDT >= 90 have very high model confidence, "
              "while residues with 90 > pLDDT >= 70 are classified as "
              "confident. Residues with 70 > pLDDT >= 50 have low "
              "confidence, and residues with pLDDT < 50 correspond to very "
              "low confidence.")
    assert quoted in " ".join(section().split())
    for mark in ("doi:10.1093/nar/gkab1061", "PMID 34791371", "PMC8728224"):
        assert mark in section()
    # The whole-model floor is the edge of the confident band, in the code.
    assert predicted.MIN_GLOBAL_PLDDT == 70.0
    assert "`MIN_GLOBAL_PLDDT`" in section()


def test_the_b_factor_column_of_a_predicted_model_is_declared_pLDDT():
    said = " ".join(section().split())
    assert ("AlphaFold DB stores these values in the B-factor fields of the "
            "mmCIF and PDB files available for download" in said)
    assert "is **not** the displacement parameter" in said
    assert "within-chain z score of a model confidence estimate" in said
    assert "share a column name and nothing else" in said
    assert "`bfactor` in this frame is pLDDT" in said


def test_the_direction_constant_is_the_one_the_code_carries_and_is_not_moved():
    assert DIRECTION["bfactor_z"] == 1
    said = " ".join(section().split())
    assert "`episieve.featscore.DIRECTION` is +1 for `bfactor_z`" in said
    assert "That constant is not changed for this frame" in said
    assert "the mobility account predicts a negative gain" in said
    assert "No direction constant is reversed after a figure is seen." in said


def test_the_per_residue_gate_is_declared_out_of_the_primary_with_a_reason():
    said = " ".join(section().split())
    assert predicted.MIN_PLDDT == 70.0
    assert "**No per-residue gate in the primary.**" in said
    assert "it would thin exactly the part of the surface" in said
    assert "**As a sensitivity, specified now**" in said
    assert "It does not replace the primary" in said


def test_the_controls_carry_the_geometry_argument_and_it_is_falsifiable():
    said = " ".join(section().split())
    assert "the predicted geometry is usable for this measurement" in said
    assert "the geometry is not usable for this measurement" in said
    assert "No numeric agreement threshold is set" in said
    assert "the comparison is made on the intervals" in said


def test_the_conclusions_cover_both_signs_before_the_numbers():
    said = " ".join(section().split())
    assert "### What will be concluded, written before the numbers" in said
    assert "it says that pLDDT carries epitope signal" in said
    assert "It is not reported as a recovery of the bound-frame figure" in said
    assert ("No outcome of this frame revises the committed "
            "bound-against-free estimate" in said)


def test_the_frame_declares_what_it_cannot_do_and_what_it_will_not_do():
    said = " ".join(section().split())
    assert "the predicted frame is a monomer" in said
    assert "No stratified figure of this frame is reported" in said
    assert "no mirror, proxy or alternative host is sought" in said
    assert "No antigen is dropped for its result" in said
    assert "No new index and no new tolerance is introduced." in said
