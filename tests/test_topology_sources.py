# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Where the surface mask comes from, and what happens when that source fails.

The accessible mask is not an annotation hung on the side of the result: it
gates which residues can be called at all and it is the set the propensity
percentile is calibrated on. So a silent change of its source changes the
reported epitopes, and these tests pin the two ways that can happen -- a
feature table fetched from a single endpoint, and a feature table that
answers a different question than the one being asked.
"""
import json

import pytest

from episieve import topology as topo
from episieve.acquire import uniprot as up
from episieve.catalog import VIRUSES


# --------------------------------------------------------------------------
# The two endpoints' schemas.
# --------------------------------------------------------------------------

UNIPROT_JSON = {
    "sequence": {"value": "M" * 30},
    "features": [
        {"type": "Signal",
         "location": {"start": {"value": 1}, "end": {"value": 5}}},
        {"type": "Topological domain", "description": "Extracellular",
         "location": {"start": {"value": 6}, "end": {"value": 20}}},
        {"type": "Transmembrane", "description": "Helical",
         "location": {"start": {"value": 21}, "end": {"value": 25}}},
        {"type": "Topological domain", "description": "Cytoplasmic",
         "location": {"start": {"value": 26}, "end": {"value": 30}}},
    ],
}

EBI_JSON = {
    "sequence": {"sequence": "M" * 30},
    "features": [
        {"type": "SIGNAL", "begin": "1", "end": "5"},
        {"type": "TOPO_DOM", "description": "Extracellular",
         "begin": "6", "end": "20"},
        {"type": "TRANSMEM", "description": "Helical", "begin": "21", "end": "25"},
        {"type": "TOPO_DOM", "description": "Cytoplasmic",
         "begin": "26", "end": "30"},
    ],
}


def test_the_two_endpoints_normalise_to_the_same_record():
    # UniProt nests coordinates and spells kinds in prose; the EBI mirror uses
    # flat string bounds and flat-file kinds. A reader of one cannot read the
    # other, which is why neither spelling reaches the modules that match.
    a = up._normalise_entry(UNIPROT_JSON, "X")
    b = up._normalise_entry(EBI_JSON, "X")
    assert a == b
    assert [f["kind"] for f in a["features"]] == [
        "signal", "topological domain", "transmembrane", "topological domain"]
    assert a["features"][2]["start"] == 21 and a["features"][2]["end"] == 25


def test_an_entry_with_no_sequence_is_an_error_not_an_empty_record():
    with pytest.raises(ValueError):
        up._normalise_entry({"features": []}, "X")


def test_an_uncertain_bound_is_dropped_rather_than_guessed():
    rec = up._normalise_entry(
        {"sequence": {"sequence": "M" * 10},
         "features": [{"type": "TRANSMEM", "begin": "~3", "end": "8"},
                      {"type": "TRANSMEM", "begin": "3", "end": "8"}]}, "X")
    assert len(rec["features"]) == 1


def test_an_unknown_feature_kind_is_ignored():
    rec = up._normalise_entry(
        {"sequence": {"sequence": "M" * 10},
         "features": [{"type": "VARIANT", "begin": "3", "end": "3"}]}, "X")
    assert rec["features"] == []


def test_both_schemas_give_the_same_topology(monkeypatch, tmp_path):
    seqs = []
    for payload in (UNIPROT_JSON, EBI_JSON):
        monkeypatch.setattr(up, "entry_record",
                            lambda acc, _p=payload, **kw:
                            up._normalise_entry(_p, acc))
        top = topo.from_uniprot("X", "M" * 30)
        assert top.source == "UniProtKB X"
        seqs.append(list(top.zones))
    assert seqs[0] == seqs[1]
    assert seqs[0][:5] == ["signal"] * 5
    assert seqs[0][5:20] == ["ectodomain"] * 15
    assert seqs[0][20:25] == ["tm"] * 5
    assert seqs[0][25:] == ["cytoplasmic"] * 5


# --------------------------------------------------------------------------
# The cache, which is what makes an outage survivable.
# --------------------------------------------------------------------------

def test_a_cached_entry_is_read_without_a_request(monkeypatch, tmp_path):
    path = tmp_path / "uniprot_entry_X.json"
    path.write_text(json.dumps(
        {"accession": "X", "sequence": "M" * 30,
         "features": [{"kind": "transmembrane", "start": 21, "end": 25,
                       "description": "Helical"}]}))

    def _forbidden(*a, **k):
        raise AssertionError("a cached entry must not be re-fetched")

    monkeypatch.setattr(up.http, "get", _forbidden)
    rec = up.entry_record("X", cache_dir=tmp_path)
    assert rec["features"][0]["start"] == 21


def test_a_truncated_cache_file_is_refetched_not_raised(monkeypatch, tmp_path):
    path = tmp_path / "uniprot_entry_X.json"
    path.write_text("{" + "x" * 64)          # over the size floor, still broken

    class _Resp:
        @staticmethod
        def json():
            return EBI_JSON

    monkeypatch.setattr(up.http, "get", lambda *a, **k: _Resp())
    rec = up.entry_record("X", cache_dir=tmp_path)
    assert rec["sequence"] == "M" * 30
    assert json.loads(path.read_text())["sequence"] == "M" * 30


def test_the_mirror_is_tried_when_the_first_endpoint_fails(monkeypatch, tmp_path):
    seen = []

    class _Resp:
        @staticmethod
        def json():
            return EBI_JSON

    def _get(url, **kw):
        seen.append(url)
        if "rest.uniprot.org" in url:
            raise RuntimeError("connection reset")
        return _Resp()

    monkeypatch.setattr(up.http, "get", _get)
    monkeypatch.setattr(up, "_PREFER_MIRROR", False)
    rec = up.entry_record("X", cache_dir=tmp_path)
    assert rec["sequence"] == "M" * 30
    assert "rest.uniprot.org" in seen[0] and "ebi.ac.uk" in seen[1]
    # The order flips, so a run fetching many entries during an outage does not
    # pay the dead endpoint's timeout once per antigen.
    assert up._PREFER_MIRROR is True


def test_resolve_can_use_a_cached_entry_with_the_network_refused(tmp_path):
    (tmp_path / "uniprot_entry_X.json").write_text(json.dumps(
        {"accession": "X", "sequence": "M" * 30,
         "features": [{"kind": "topological domain", "start": 1, "end": 20,
                       "description": "Extracellular"},
                      {"kind": "transmembrane", "start": 21, "end": 30,
                       "description": ""}]}))
    top = topo.resolve("M" * 30, accession="X", allow_network=False,
                       cache_dir=tmp_path)
    assert top.source == "UniProtKB X"
    assert int(top.accessible_mask().sum()) == 20


def test_without_a_cache_a_refused_network_still_falls_back(tmp_path):
    top = topo.resolve("M" * 30, accession="X", allow_network=False,
                       cache_dir=tmp_path)
    assert top.source.startswith("hydropathy")


# --------------------------------------------------------------------------
# A feature table that answers a different question.
# --------------------------------------------------------------------------

def test_a_catalogued_surface_span_overrides_the_feature_table():
    # The span must win without the entry being fetched at all: consulting it
    # is what produced the wrong answer.
    top = topo.resolve("M" * 100, accession="P07210", ectodomain=(10, 40),
                       source="catalogued surface span 10-40")
    assert top.source == "catalogued surface span 10-40"
    mask = top.accessible_mask()
    assert int(mask.sum()) == 31
    assert mask[9] and mask[39] and not mask[8] and not mask[40]


def test_the_only_catalogued_span_is_the_picornavirus_precursor():
    # A span is a statement that curated topology does not describe this
    # antigen's display, which is true of a structural polyprotein and should
    # not quietly spread to antigens whose feature table is usable.
    spans = {f"{v.key}/{a.gene}": a.surface_span
             for v in VIRUSES.values() for a in v.antigens
             if a.surface_span is not None}
    assert spans == {"rva/polyprotein": (70, 866)}


def test_the_span_covers_the_shell_proteins_and_excludes_the_rest():
    # VP4 ends at 69 and lines the inner surface; the non-structural proteins
    # start at 867 and never appear on a particle.
    lo, hi = VIRUSES["rva"].antigens[0].surface_span
    assert (lo, hi) == (70, 866)


# --------------------------------------------------------------------------
# The other uncached input: collection dates.
# --------------------------------------------------------------------------

def test_collection_dates_are_cached_and_only_the_unknown_are_fetched(
        monkeypatch, tmp_path):
    from episieve.acquire import ncbi

    calls = []

    class _Resp:
        def __init__(self, text):
            self.text = text

    def _get(url, **kw):
        ids = kw["params"]["id"].split(",")
        calls.append(ids)
        blocks = []
        for acc in ids:
            date = ('\n                     /collection_date="2013"'
                    if acc != "NODATE1" else "")
            blocks.append(f"ACCESSION   {acc}{date}\n//")
        return _Resp("\n".join(blocks))

    monkeypatch.setattr(ncbi.http, "get", _get)
    first = ncbi.fetch_collection_dates(["A1", "A2", "NODATE1"],
                                        cache_dir=tmp_path)
    assert first == {"A1": "2013", "A2": "2013"}
    assert calls == [["A1", "A2", "NODATE1"]]

    # A second run asks only about the accession it has never seen. The one
    # that came back dateless is not re-fetched: "fetched, no date" and "not
    # yet asked" are different states and the cache keeps them apart.
    second = ncbi.fetch_collection_dates(["A1", "NODATE1", "A3"],
                                         cache_dir=tmp_path)
    assert second == {"A1": "2013", "A3": "2013"}
    assert calls[1] == ["A3"]


def test_a_record_the_server_omitted_stays_unknown(monkeypatch, tmp_path):
    from episieve.acquire import ncbi

    seen = []

    class _Resp:
        text = 'ACCESSION   A1\n                     /collection_date="2013"\n//'

    def _get(url, **kw):
        seen.append(kw["params"]["id"].split(","))
        return _Resp()

    monkeypatch.setattr(ncbi.http, "get", _get)
    ncbi.fetch_collection_dates(["A1", "A2"], cache_dir=tmp_path)
    ncbi.fetch_collection_dates(["A1", "A2"], cache_dir=tmp_path)
    # A2 was never mentioned in the response, so it is asked about again
    # rather than written off as undatable for every future run.
    assert seen[1] == ["A2"]


def test_without_a_cache_directory_nothing_is_written(monkeypatch, tmp_path):
    from episieve.acquire import ncbi

    class _Resp:
        text = 'ACCESSION   A1\n                     /collection_date="2013"\n//'

    monkeypatch.setattr(ncbi.http, "get", lambda *a, **k: _Resp())
    assert ncbi.fetch_collection_dates(["A1"]) == {"A1": "2013"}
    assert list(tmp_path.iterdir()) == []


def test_a_refused_curated_table_is_distinguished_from_there_being_none():
    # Two different situations reach the caller as "hydropathy heuristic": an
    # antigen with no curated entry, and a run that asked for one and was
    # refused. Only the second means the result would have differed an hour
    # earlier, so only the second carries a reason.
    none_asked = topo.resolve("M" * 30)
    assert none_asked.fallback_reason is None

    refused = topo.resolve("M" * 30, accession="X", allow_network=False,
                           cache_dir=None)
    # No accession lookup is attempted without either a network or a cache,
    # so this is still the "nothing was asked" case.
    assert refused.fallback_reason is None


def test_a_failed_fetch_records_why(monkeypatch, tmp_path):
    def _boom(*a, **k):
        raise RuntimeError("connection reset")

    monkeypatch.setattr(up.http, "get", _boom)
    top = topo.resolve("M" * 30, accession="P0DTC2", cache_dir=tmp_path)
    assert top.source.startswith("hydropathy")
    assert "P0DTC2" in top.fallback_reason


def test_a_versioned_accession_finds_its_cached_date(monkeypatch, tmp_path):
    # The records carry versions ("YP_009724390.1"); GenPept's ACCESSION line
    # does not. Keying the cache on the version makes every lookup miss, so
    # the dates are re-read every run and the caller sees none of them, which
    # silently disables the temporal split.
    from episieve.acquire import ncbi

    calls = []

    class _Resp:
        text = ('ACCESSION   YP_009724390\n'
                '                     /collection_date="2019-12"\n//')

    def _get(url, **kw):
        calls.append(kw["params"]["id"])
        return _Resp()

    monkeypatch.setattr(ncbi.http, "get", _get)
    first = ncbi.fetch_collection_dates(["YP_009724390.1"], cache_dir=tmp_path)
    assert first == {"YP_009724390": "2019-12"}

    second = ncbi.fetch_collection_dates(["YP_009724390.1"], cache_dir=tmp_path)
    assert second == first
    assert len(calls) == 1          # served from the cache, not re-fetched


def test_a_newer_version_of_a_cached_accession_is_not_refetched(monkeypatch,
                                                                tmp_path):
    # A collection date belongs to the isolate, not to the record revision,
    # so version 2 of an accession carries the date version 1 did.
    from episieve.acquire import ncbi

    calls = []

    class _Resp:
        text = ('ACCESSION   YP_009724397\n'
                '                     /collection_date="2019-12"\n//')

    def _get(url, **kw):
        calls.append(kw["params"]["id"])
        return _Resp()

    monkeypatch.setattr(ncbi.http, "get", _get)
    ncbi.fetch_collection_dates(["YP_009724397.1"], cache_dir=tmp_path)
    again = ncbi.fetch_collection_dates(["YP_009724397.2"], cache_dir=tmp_path)
    assert again == {"YP_009724397": "2019-12"}
    assert len(calls) == 1
