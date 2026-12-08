# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Curated glycosylation, which is reported and never scored.

A sequon is necessary but not sufficient for occupancy, so an entry that
names the site is better evidence than the triplet alone. It is reported
beside the sequence-based prior rather than folded into it, because the
annotation says the site is used and not how often, and because an entry's
coverage reflects how much attention the antigen has had. These tests pin
both halves: that the annotation is carried onto the reference through the
alignment, and that no number derived from it reaches a score.
"""
import json

import numpy as np

from episieve import glycan


SEQ = ("MNLTAAANVTAAANGTAAA"          # three sequons at 1, 7, 13
       "KKKKKKKKKKKKKKKKKKKK")


def _entry(tmp_path, acc, sequence, feats):
    (tmp_path / f"uniprot_entry_{acc}.json").write_text(json.dumps(
        {"accession": acc, "sequence": sequence, "features": feats}))


def test_a_named_site_is_marked_and_an_unnamed_one_is_not(tmp_path):
    _entry(tmp_path, "X", SEQ, [
        {"kind": "glycosylation", "start": 2, "end": 2,
         "description": "N-linked (GlcNAc...) asparagine"},
    ])
    obs = glycan.curated_sites("X", SEQ, cache_dir=tmp_path,
                               allow_network=False)
    assert obs == {2: "N-linked (GlcNAc...) asparagine"}
    sites = glycan.find_sequons(SEQ, obs)
    marked = {s.position: bool(s.observed) for s in sites}
    assert marked[2] is True
    assert all(v is False for k, v in marked.items() if k != 2)
    assert "observed" in str(next(s for s in sites if s.position == 2))


def test_o_linked_features_are_excluded(tmp_path):
    # The mucin-like track is a separate, sequence-based estimate; counting
    # O-linked sites here would report the same thing twice.
    _entry(tmp_path, "X", SEQ, [
        {"kind": "glycosylation", "start": 2, "end": 2,
         "description": "O-linked (GalNAc...) threonine"},
    ])
    assert glycan.curated_sites("X", SEQ, cache_dir=tmp_path,
                                allow_network=False) == {}


def test_a_site_whose_residue_is_not_an_asparagine_is_dropped(tmp_path):
    # A mapped position carrying a different residue is a site this strain
    # has lost, not a site to mark.
    _entry(tmp_path, "X", SEQ, [
        {"kind": "glycosylation", "start": 5, "end": 5,
         "description": "N-linked (GlcNAc...) asparagine"},
    ])
    assert SEQ[4] != "N"
    assert glycan.curated_sites("X", SEQ, cache_dir=tmp_path,
                                allow_network=False) == {}


def test_the_annotation_is_carried_through_the_alignment(tmp_path):
    # The entry's coordinates belong to the entry's own sequence. Here the
    # entry has one extra residue near the N terminus, so its position 3 is
    # the reference's position 2; taking the number as given would mark the
    # wrong residue, and the reference has no Asn at 3 to mark.
    entry_seq = "MGNLTAAANVTAAAANGTAAA" + "K" * 20
    _entry(tmp_path, "Y", entry_seq, [
        {"kind": "glycosylation", "start": 3, "end": 3,
         "description": "N-linked (GlcNAc...) asparagine"},
    ])
    obs = glycan.curated_sites("Y", SEQ, cache_dir=tmp_path,
                               allow_network=False)
    assert obs and list(obs) == [2]


def test_the_shielding_track_is_identical_with_and_without_the_annotation(
        tmp_path):
    # The whole point: this is provenance, not a score. Both the per-residue
    # shielding and every site's prior must be untouched.
    plain = glycan.from_sequence(SEQ)
    marked = glycan.from_sequence(SEQ, None, {2: "N-linked (GlcNAc...)"})
    np.testing.assert_array_equal(plain.shielding, marked.shielding)
    assert [s.occupancy_prior for s in plain.sites] == \
           [s.occupancy_prior for s in marked.sites]
    np.testing.assert_array_equal(plain.mucin_like, marked.mucin_like)
    assert marked.summary() != plain.summary()     # only the wording differs
    assert "1 annotated N-linked in UniProtKB" in marked.summary()


def test_no_annotation_leaves_the_summary_as_it_was(tmp_path):
    assert "annotated" not in glycan.from_sequence(SEQ).summary()


def test_a_missing_entry_raises_rather_than_returning_nothing(tmp_path):
    # Silently returning an empty map would report every sequon as merely
    # predicted on an antigen whose entry names them all.
    import pytest
    with pytest.raises(Exception):
        glycan.curated_sites("ZZZ", SEQ, cache_dir=tmp_path,
                             allow_network=False)
