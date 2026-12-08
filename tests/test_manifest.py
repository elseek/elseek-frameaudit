# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""A run declares its own shards, and refuses to load a changed one.

These pin the defect the module exists to prevent: two generations of shards
in one directory, collected by a glob, each shared entry counted twice.
"""
import json

import pytest

from episieve import manifest as mf


def _shard(tmp_path, name, rows):
    p = tmp_path / name
    p.write_text("".join(json.dumps({"pdb_id": r}) + "\n" for r in rows))
    return p


def test_a_run_lists_its_shards_with_their_row_counts_and_digests(tmp_path):
    a = _shard(tmp_path, "catalog_2A.jsonl", ["7bz5", "6m0j"])
    b = _shard(tmp_path, "catalog_2B.jsonl", ["4fqj"])
    body = mf.write(tmp_path / "manifest.json", run="catalog",
                    shards=[a, b], parameters={"cutoff": 4.5})
    assert body["run"] == "catalog"
    assert body["rows"] == 3
    assert [s["name"] for s in body["shards"]] == ["catalog_2A.jsonl",
                                                   "catalog_2B.jsonl"]
    assert [s["rows"] for s in body["shards"]] == [2, 1]
    assert body["parameters"] == {"cutoff": 4.5}
    assert all(len(s["sha256"]) == 64 for s in body["shards"])


def test_resolve_returns_the_shards_in_the_order_they_were_declared(tmp_path):
    # A harvest shards by virus and reads its shards back in that order. The
    # filesystem's order is not the run's order.
    paths = [_shard(tmp_path, n, ["x"]) for n in
             ("shard_C.jsonl", "shard_A.jsonl", "shard_B.jsonl")]
    mf.write(tmp_path / "m.json", run="r", shards=paths)
    assert [p.name for p in mf.resolve(tmp_path / "m.json")] == [
        "shard_C.jsonl", "shard_A.jsonl", "shard_B.jsonl"]


def test_a_shard_from_another_run_is_not_picked_up(tmp_path):
    # The whole point. The first generation stays on disk; a glob would match
    # it, the manifest does not.
    old = _shard(tmp_path, "catalog_A.jsonl", ["7bz5", "6m0j"])
    new = _shard(tmp_path, "catalog_2A.jsonl", ["7bz5", "6m0j", "4fqj"])
    mf.write(tmp_path / "m.json", run="second", shards=[new])
    resolved = mf.resolve(tmp_path / "m.json")
    assert resolved == [new]
    assert old.exists()
    assert mf.rows(tmp_path / "m.json") == 3


def test_a_changed_shard_refuses_to_load(tmp_path):
    a = _shard(tmp_path, "s.jsonl", ["7bz5"])
    mf.write(tmp_path / "m.json", run="r", shards=[a])
    a.write_text(a.read_text() + json.dumps({"pdb_id": "6m0j"}) + "\n")
    with pytest.raises(mf.ManifestMismatch) as exc:
        mf.resolve(tmp_path / "m.json")
    assert "has changed" in str(exc.value)
    # Without verification the caller gets the path and owns the consequence.
    assert mf.resolve(tmp_path / "m.json", verify=False) == [a]


def test_a_missing_shard_refuses_to_load(tmp_path):
    a = _shard(tmp_path, "s.jsonl", ["7bz5"])
    mf.write(tmp_path / "m.json", run="r", shards=[a])
    a.unlink()
    with pytest.raises(mf.ManifestMismatch) as exc:
        mf.resolve(tmp_path / "m.json")
    assert "absent" in str(exc.value)


def test_the_same_shard_cannot_be_declared_twice(tmp_path):
    a = _shard(tmp_path, "s.jsonl", ["7bz5"])
    with pytest.raises(mf.ManifestMismatch) as exc:
        mf.write(tmp_path / "m.json", run="r", shards=[a, a])
    assert "listed twice" in str(exc.value)


def test_paths_resolve_against_the_manifests_own_directory(tmp_path):
    # A run can be moved whole without its manifest being rewritten.
    first = tmp_path / "first"
    first.mkdir()
    a = _shard(first, "s.jsonl", ["7bz5"])
    mf.write(first / "m.json", run="r", shards=[a])
    second = tmp_path / "second"
    first.rename(second)
    assert mf.resolve(second / "m.json") == [second / "s.jsonl"]


def test_an_unknown_manifest_version_refuses_to_load(tmp_path):
    p = tmp_path / "m.json"
    p.write_text(json.dumps({"manifest_version": 99, "run": "r",
                             "shards": [], "rows": 0}))
    with pytest.raises(mf.ManifestMismatch) as exc:
        mf.read(p)
    assert "version" in str(exc.value)


def test_no_date_or_time_is_recorded(tmp_path):
    # Output carrying a timestamp makes two identical runs differ.
    a = _shard(tmp_path, "s.jsonl", ["7bz5"])
    body = mf.write(tmp_path / "m.json", run="r", shards=[a])
    text = (tmp_path / "m.json").read_text().lower()
    for word in ("date", "time", "generated", "stamp", "utc"):
        assert word not in text
    assert set(body) == {"manifest_version", "run", "parameters", "shards",
                         "rows"}
