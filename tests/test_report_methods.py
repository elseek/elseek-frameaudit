# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The Methods paragraph has to be usable as one.

A methods paragraph is the part of the output a reader is asked to trust
without re-running anything, so the two things it can get wrong without
being obviously broken are tested here: leaving out which sequences were
screened, and describing a re-numbering as if coordinates had been taken
from a different protein.
"""
from types import SimpleNamespace as NS

import numpy as np
import pytest

from episieve import report
from episieve.pipeline import RunConfig
from episieve.structure import Homology, StructureRecord


def _run(vkey="sars2", vname="SARS-CoV-2", gene="S", acc="YP_009724390.1",
         structure=None):
    """The smallest object methods_text reads without branching elsewhere."""
    n = 40
    return NS(
        virus=NS(key=vkey, name=vname),
        antigen=NS(gene=gene, reference=acc, surface_span=None),
        alignment=NS(method="pairwise-to-reference"),
        topology=NS(source="UniProtKB"),
        conservation=NS(depth=100, effective_depth=42.0),
        profiles=NS(sequence="A" * n),
        epitopes=[],
        tcell=None, structure=structure, shield=None, drift=None,
        patches=[], developability=None, selfsim=None, coverage=None,
        escape_sites=None, summary=NS(),
    )


def _track(rec):
    return NS(record=rec, rsa=np.zeros(40), protrusion=np.zeros(40),
              bfactor=np.zeros(40), modelled=np.ones(40, dtype=bool))


def _record(**kw):
    """A real record, so a field added to it cannot pass unnoticed here."""
    fields = dict(pdb_id="6vxx", uniprot="P0DTC2", title="spike",
                  method="Electron Microscopy", resolution=2.8,
                  conformation="prefusion")
    fields.update(kw)
    return StructureRecord(**fields)


def _structure(template, identity, own_accession):
    hom = Homology(template=template, identity=identity, aligned=560,
                   offsets={}, own_accession=own_accession)
    return _track(_record(homology=hom))


def _predicted(mean_plddt=78.4, floor=70.0, model_plddt=71.2):
    rec = _record(pdb_id="AF-P03423-F1", method="predicted model",
                  resolution=None, conformation="unknown",
                  predicted="AF-P03423-F1 (ColabFold v1.6.2)",
                  min_plddt=floor, mean_plddt=mean_plddt,
                  model_plddt=model_plddt)
    return _track(rec)


# --------------------------------------------------------------------------
# What was screened.
# --------------------------------------------------------------------------

def test_the_methods_paragraph_names_every_antigen_with_its_accession():
    runs = [_run(), _run("flua", "influenza A", "HA", "NP_040980.1")]
    text = report.methods_text(RunConfig(), runs)
    assert "SARS-CoV-2 S (YP_009724390.1)" in text
    assert "influenza A HA (NP_040980.1)" in text
    assert "and influenza A HA" in text       # the two-item form, no comma


def test_a_supplied_sequence_is_named_as_supplied_not_as_a_catalogue_entry():
    # --fasta runs carry virus.key "user"; calling the file's own header a
    # RefSeq accession would be a false provenance claim.
    text = report.methods_text(RunConfig(), [_run("user", "user", "seq", "mypep")])
    assert "the supplied sequence mypep" in text
    assert "user seq" not in text


def test_beyond_ten_antigens_the_list_gives_way_to_the_table():
    runs = [_run("v%d" % i, "virus %d" % i, "G", "ACC%d" % i) for i in range(11)]
    text = report.methods_text(RunConfig(), runs)
    assert "11 antigens were screened" in text
    assert "antigens.tsv" in text
    assert "ACC0" not in text


@pytest.mark.parametrize("items,expected", [
    ([], ""),
    (["a"], "a"),
    (["a", "b"], "a and b"),
    (["a", "b", "c"], "a, b and c"),
])
def test_the_list_reads_as_prose(items, expected):
    assert report._listed(items) == expected


# --------------------------------------------------------------------------
# Transfer versus re-numbering: two different claims about provenance.
# --------------------------------------------------------------------------

def test_a_relatives_coordinates_are_reported_as_a_transfer():
    run = _run(structure=_structure("P0DTC2-rel", 0.78, own_accession=False))
    text = report.methods_text(RunConfig(), [run])
    assert "no structure is deposited under the antigen's own accession" in text
    assert "exposure was read from a close relative instead" in text
    assert "annotates a different isolate" not in text


def test_the_antigens_own_entry_is_reported_as_a_renumbering_not_a_transfer():
    # The coordinates are the antigen's; only the numbering came from an
    # entry annotating another isolate. Calling that a transfer from a
    # relative would misstate where the structure came from.
    run = _run(structure=_structure("P03452", 0.9858, own_accession=True))
    text = report.methods_text(RunConfig(), [run])
    assert "annotates a different isolate" in text
    assert "P03452, 98.6% identity" in text
    assert "read from a close relative" not in text


def test_the_two_cases_are_counted_apart_when_both_occur():
    runs = [_run(structure=_structure("P03452", 0.9858, own_accession=True)),
            _run("flua", "influenza A", "HA", "NP_040980.1",
                 structure=_structure("Q9IGQ6", 0.81, own_accession=False))]
    text = report.methods_text(RunConfig(), runs)
    assert "For 1 antigen(s) the UniProt entry" in text
    assert "For 1 of 2 antigens no structure is deposited" in text


def test_a_structure_under_the_antigens_own_entry_claims_neither():
    run = _run(structure=_structure("", 0.0, own_accession=False))
    run.structure.record.homology = None
    text = report.methods_text(RunConfig(), [run])
    assert "annotates a different isolate" not in text
    assert "read from a close relative" not in text
    assert "Structures used: sars2/S 6VXX (prefusion)" in text


def test_the_paragraph_survives_an_empty_run_list():
    # write_methods is called before the shortlist is known to be non-empty.
    text = report.methods_text(RunConfig(), [])
    assert "EpiSieve" in text
    assert "  " not in text                   # no gap left by the empty subject


def test_a_catalogued_surface_span_gets_its_own_clause_in_the_methods():
    run = _run("rva", "Rhinovirus A", "polyprotein", "NP_042288.1")
    run.antigen.surface_span = (70, 866)
    run.topology.source = "catalogued surface span 70-866"
    text = report.methods_text(RunConfig(), [run])
    # The span is not a database and must not be listed as one beside UniProt.
    assert "from a catalogued surface span" in text
    assert "UniProtKB, catalogued" not in text
    assert "Rhinovirus A polyprotein (70-866)" in text
    assert "describes the infected cell and not the particle" in text


# --------------------------------------------------------------------------
# A screen that did not run must not be described as one that found nothing.
# --------------------------------------------------------------------------

def _selfsim(*, n_residues, cross):
    """A self-similarity holder, with or without a human proteome behind it."""
    from episieve.selfsim import SelfReport, SelfSimilarity
    rep = SelfReport(peptide="ABCDEFGHIK", start=10, end=19,
                     cross_length=7 if cross else 0,
                     cross_antigen="flua/HA" if cross else "")
    return SelfSimilarity(uniprot="P0DTC2",
                          proteome="human (UP000005640)" if n_residues
                          else "not screened",
                          reports=[rep],
                          chance_rates={6: 0.133} if n_residues else {},
                          n_proteins=20417 if n_residues else 0,
                          n_residues=n_residues)


def test_a_panel_only_holder_does_not_claim_the_human_proteome_was_searched():
    """The bug this pins: a holder created for the panel pass alone carries
    zeroed human fields, and writing the human sentence from it reports
    "0 proteins" and an empty chance-rate list, which reads as a measured
    absence of mimicry rather than as a screen that was never run."""
    run = _run()
    run.selfsim = _selfsim(n_residues=0, cross=True)
    text = report.methods_text(RunConfig(), [run])
    assert "mimicry of human protein" not in text
    assert "not screened" not in text
    assert "0 proteins" not in text


def test_the_panel_comparison_is_described_when_it_found_a_match():
    run = _run()
    run.selfsim = _selfsim(n_residues=0, cross=True)
    text = report.methods_text(RunConfig(), [run])
    assert "compared with the other antigens screened" in text
    assert "longest identical stretch 7 residues" in text


def test_the_human_screen_is_described_when_it_ran():
    run = _run()
    run.selfsim = _selfsim(n_residues=11_000_000, cross=False)
    text = report.methods_text(RunConfig(), [run])
    assert "mimicry of human protein" in text
    assert "20417 proteins" in text
    assert "6 residues 13.3%" in text


def test_neither_sentence_appears_when_nothing_was_screened():
    run = _run()
    run.selfsim = _selfsim(n_residues=0, cross=False)
    text = report.methods_text(RunConfig(), [run])
    assert "mimicry of human protein" not in text
    assert "compared with the other antigens screened" not in text


# --------------------------------------------------------------------------
# A tier that did not run must not be described in the past tense.
# --------------------------------------------------------------------------

def _shield(source, n_observed=0, n_sites=2):
    from episieve.glycan import GlycanShield, GlycanSite
    sites = [GlycanSite(position=10 + i, sequon="NST", occupancy_prior=0.7,
                        observed="N-linked" if i < n_observed else None)
             for i in range(n_sites)]
    return GlycanShield(sites=sites, shielding=np.zeros(40), source=source)


def test_no_cone_is_claimed_when_no_structure_was_used():
    """The bug this pins: the cone clause was written for every run, so an
    antigen with nothing deposited - or an install without Biopython -
    reported a geometric projection that had not been performed."""
    run = _run()
    run.shield = _shield("sequence")
    text = report.methods_text(RunConfig(), [run])
    assert "distance-graded cone" not in text
    assert "only the sequon triplet itself was marked" in text


def test_the_cone_is_described_when_coordinates_were_used():
    run = _run()
    run.shield = _shield("structure (2/2 sequons modelled)")
    text = report.methods_text(RunConfig(), [run])
    assert "distance-graded cone" in text
    assert "only the sequon triplet itself was marked" not in text


def test_both_clauses_appear_when_the_run_is_mixed():
    modelled, flat = _run(gene="S"), _run(gene="HA", acc="NP_040980.1")
    modelled.shield = _shield("structure (2/2 sequons modelled)")
    flat.shield = _shield("sequence")
    text = report.methods_text(RunConfig(), [modelled, flat])
    assert "For the 1 antigen with coordinates" in text
    assert "For the remaining 1, with no coordinates" in text


def test_annotated_sequons_are_counted_and_disclaimed():
    run = _run()
    run.shield = _shield("sequence", n_observed=2, n_sites=2)
    text = report.methods_text(RunConfig(), [run])
    assert "of which 2 coincide with an N-linked glycosylation feature" in text
    assert "does not enter the occupancy prior" in text


def test_nothing_is_said_about_annotation_when_the_entry_had_none():
    run = _run()
    run.shield = _shield("sequence", n_observed=0)
    text = report.methods_text(RunConfig(), [run])
    assert "coincide with an N-linked glycosylation feature" not in text


# --------------------------------------------------------------------------
# A prediction must never read as a measurement.
# --------------------------------------------------------------------------

def test_a_predicted_model_is_named_as_a_prediction_not_a_structure():
    runs = [_run(structure=_predicted())]
    text = report.methods_text(RunConfig(), runs)
    assert "prediction and not a measurement" in text
    assert "AF-P03423-F1" in text
    # The transfer wording must not be reused for it: a predicted model is
    # not a relative's coordinates, and the two have different failure modes.
    assert "exposure was read from a close relative" not in text


def test_the_predicted_paragraph_states_the_confidence_floor_and_the_monomer():
    runs = [_run(structure=_predicted(floor=70.0))]
    text = report.methods_text(RunConfig(), runs)
    assert "pLDDT 70" in text
    assert "monomer" in text
    # Why the two geometric screens were withheld, not merely that they were.
    assert "no conformational patch was grown" in text


def test_a_predicted_model_is_counted_apart_from_a_transfer():
    runs = [_run(gene="F", structure=_predicted()),
            _run(gene="G", structure=_structure("P03420", 0.81, False))]
    text = report.methods_text(RunConfig(), runs)
    assert "For 1 of 2 antigens neither the antigen's own accession" in text
    assert "For 1 of 2 antigens no structure is deposited" in text


def test_an_experimental_structure_claims_no_prediction():
    runs = [_run(structure=_structure("P0DTC2", 1.0, True))]
    text = report.methods_text(RunConfig(), runs)
    assert "AlphaFold" not in text
    assert "prediction and not a measurement" not in text


def test_the_two_confidence_means_are_both_reported_and_distinguished():
    """A model can be mostly low confidence and still have a confident core.

    Reporting only the mean over the residues used would hide how much of the
    model was thrown away; reporting only the whole-model mean would
    understate the part that was measured.
    """
    runs = [_run(structure=_predicted(mean_plddt=90.7, model_plddt=84.1))]
    text = report.methods_text(RunConfig(), runs)
    assert "84.1 over the model" in text
    assert "90.7 over the residues used" in text
