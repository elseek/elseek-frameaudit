# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Positive controls that need the network, skipped unless asked for.

These are the checks that cannot be made offline: that a remote service
answers, that its table parses, and that the cut-off applied to the parsed
table recovers an answer already known to be true. They are skipped by default
so that the offline suite stays the gate, and run with

    EPISIEVE_NETWORK_TESTS=1 pytest tests/test_network_controls.py

An empty result from a remote predictor and a working predictor that happens to
find nothing look the same in the output. The only way to tell them apart is to
submit a sequence whose answer is in the literature, which is what these do.
"""

import os

import pytest

from episieve import tcell, transfer

pytestmark = pytest.mark.skipif(
    not os.environ.get("EPISIEVE_NETWORK_TESTS"),
    reason="set EPISIEVE_NETWORK_TESTS=1 to run the controls that need network",
)

# Influenza A haemagglutinin around 306-318. PKYVKQNTLKLAT is the
# HLA-DR1-restricted peptide of the DR1 crystal structure (Stern et al. 1994,
# Nature 368:215) and the most studied class II ligand there is.
HA_FRAGMENT = (
    "SNGNFIAPEYAYKIVKKGDSTIMKSELEYGNCNTKCQTPMGAINSSMPFHNIHPLTIGEC"
    "PKYVKQNTLKLATGMRNVPEKQTR"
)
HA306 = "PKYVKQNTLKLAT"

# Influenza A matrix protein 1. GILGFVFTL at 58-66 is the HLA-A2-restricted
# epitope that most of the human class I literature is built on.
M1 = (
    "MSLLTEVETYVLSIIPSGPLKAEIAQRLEDVFAGKNTDLEVLMEWLKTRPILSPLTKGILGFVFTL"
    "TVPSERGLQRRRFVQNALNGNGDPNNMDKAVKLYRKLKREITFHGAKEISLSYSAGALASCMGLIY"
    "NRMGAVTTEVAFGLVCATCEQIADSQHRSHRQMVTTTNPLIRHENRMVLASTTAKAMEQMAGSSEQ"
    "AAEAMEVASQARQMVQAMRTIGTHPSSSAGLKNDLLENLQAYQKRMGVQMQRFK"
)
M1_58 = "GILGFVFTL"


def test_class_ii_recovers_the_dr1_crystal_ligand():
    res = tcell.predict(HA_FRAGMENT, alleles_i=[],
                        alleles_ii=["HLA-DRB1*01:01"], lengths_ii=(13, 15))
    assert res.available, res.note
    assert res.alleles_ii == ["HLA-DRB1*01:01"]
    hits = [b for b in res.bindings if b.peptide == HA306]
    assert hits, f"HA306-318 not called a binder; {len(res.bindings)} binders returned"
    best = min(res.bindings, key=lambda b: b.percentile_rank)
    assert best.peptide == HA306, (
        f"the DR1 crystal ligand should rank first, not {best.peptide}")
    assert hits[0].percentile_rank < 1.0


def test_class_i_recovers_m1_58_66():
    res = tcell.predict(M1, alleles_i=["HLA-A*02:01"], skip_class_ii=True)
    assert res.available, res.note
    hits = [b for b in res.bindings if b.peptide == M1_58]
    assert hits, f"M1 58-66 not called a binder; {len(res.bindings)} binders returned"
    assert hits[0].percentile_rank < 0.5
    ranked = sorted(res.bindings, key=lambda b: b.percentile_rank)
    assert M1_58 in [b.peptide for b in ranked[:3]]


def test_every_curated_template_still_has_the_identity_recorded_for_it():
    """The table stores the identity measured when a template was added.

    UniProt records change: a template that was revised, or an accession that
    was merged, would silently alter the transfer. The pipeline recomputes
    identity on every run, and this control checks the stored value against a
    fresh fetch so that a drift is caught here rather than in a report.
    """
    from episieve import catalog

    for key, tpl in transfer.TEMPLATES.items():
        vk, gene = key.split("/")
        virus = catalog.VIRUSES[vk]
        antigen = virus.antigen(gene)
        accession = catalog.uniprot_for(virus, antigen)
        assert accession, key
        reference = transfer.fetch_sequence(accession)
        hom = transfer.align(reference,
                             transfer.fetch_sequence(tpl.accession),
                             tpl.accession)
        assert hom.identity == pytest.approx(tpl.identity, abs=0.01), (
            f"{key}: template {tpl.accession} now {hom.identity:.3f} identical, "
            f"table says {tpl.identity:.3f}")
        assert hom.aligned / len(reference) >= transfer.MIN_ALIGNED_FRACTION


def test_a_transferred_track_covers_the_antigen_it_claims_to():
    """End to end: the relative's entry, read in the antigen's numbering.

    HPIV-3 F has no structure of its own. Bovine respirovirus 3 F does, in the
    prefusion state, and the transfer must deliver a track with most of the
    antigen modelled and a sane distribution of accessibility.
    """
    import numpy as np

    from episieve import catalog, structure as st

    virus = catalog.VIRUSES["piv3"]
    antigen = virus.antigen("F")
    accession = catalog.uniprot_for(virus, antigen)
    reference = transfer.fetch_sequence(accession)
    tpl = transfer.template_for("piv3/F")
    hom = transfer.homology_for(reference, tpl.accession)
    track = st.resolve(accession, len(reference),
                       prefer_conformation="prefusion", homology=hom)

    assert track.record.tier == "homologue"
    assert track.record.homology.template == tpl.accession
    assert track.record.uniprot == accession
    assert track.fraction_modelled > 0.5
    rsa = track.rsa[track.modelled]
    assert np.all(rsa >= 0.0)
    assert 0.05 < float(np.median(rsa)) < 0.6
    assert 0.2 < float((rsa >= st.RSA_EXPOSED).mean()) < 0.8
