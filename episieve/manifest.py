# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Name the shards that make up one harvest, so a later stage need not guess.

A sharded harvest writes one file per shard and a later stage reads them all.
Collecting them with a glob is what fails: a second run under a second set of
names leaves both generations in the directory, the glob matches both, and
every entry read by both is counted twice. That happened, and it inflated the
per-antigen entry counts of a frozen table by exactly a factor of two for the
antigens the two runs shared, while leaving the footprint counts untouched
because those are deduplicated by sequence. A silent doubling of a
denominator is the kind of defect that survives into a paper.

So a run declares itself. `write` records the shards that constitute one
harvest, each with its size, row count and SHA-256, and `resolve` hands that
list back after checking every file still matches. A missing shard or a
changed one raises rather than being skipped, because a partial label set
that looks complete is worse than one that refuses to load.

No timestamp is stored. The digest identifies a run's content, and a run that
needs a name gets one from the caller.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Dict, Iterable, List, Optional

MANIFEST_VERSION = 1


class ManifestMismatch(RuntimeError):
    """A shard the manifest names is missing, or no longer what it was."""


def digest(path: Path, *, chunk: int = 1 << 20) -> str:
    """SHA-256 of a file, read in chunks so a large shard costs no memory."""
    sha = hashlib.sha256()
    with Path(path).open("rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            sha.update(block)
    return sha.hexdigest()


def describe(path: Path) -> Dict[str, object]:
    """One shard's entry: its name, size, row count and digest.

    The row count is of non-empty lines. For the JSON-lines shards a harvest
    writes that is the record count; for a table with a header row it is one
    more than the record count. It is stored alongside the digest because it
    is the figure a reader wants when a total looks wrong, and recomputing it
    means reading the file again.
    """
    p = Path(path)
    rows = sum(1 for line in p.read_text().splitlines() if line.strip())
    return {"name": p.name, "bytes": p.stat().st_size, "rows": rows,
            "sha256": digest(p)}


def write(manifest_path: Path, *, run: str, shards: Iterable[Path],
          parameters: Optional[Dict[str, object]] = None) -> Dict[str, object]:
    """Declare the shards of one run, and return what was written.

    Shard order is preserved: a harvest that shards by virus reads its shards
    back in the order it wrote them, and a reader comparing two runs wants the
    same order rather than the filesystem's.
    """
    entries = [describe(p) for p in shards]
    names = [e["name"] for e in entries]
    if len(set(names)) != len(names):
        raise ManifestMismatch(
            "the same shard was listed twice: "
            + ", ".join(sorted({n for n in names if names.count(n) > 1})))
    body = {"manifest_version": MANIFEST_VERSION, "run": run,
            "parameters": dict(parameters or {}), "shards": entries,
            "rows": sum(int(e["rows"]) for e in entries)}
    out = Path(manifest_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(body, indent=2, sort_keys=True) + "\n")
    return body


def read(manifest_path: Path) -> Dict[str, object]:
    """The manifest as written, without touching the shards."""
    body = json.loads(Path(manifest_path).read_text())
    version = body.get("manifest_version")
    if version != MANIFEST_VERSION:
        raise ManifestMismatch(
            f"manifest version {version!r}, expected {MANIFEST_VERSION}")
    return body


def resolve(manifest_path: Path, *, verify: bool = True) -> List[Path]:
    """The shard paths of one run, checked against what was recorded.

    Paths are resolved against the manifest's own directory, so a run moves
    without its manifest having to be rewritten.
    """
    body = read(manifest_path)
    base = Path(manifest_path).parent
    paths: List[Path] = []
    for entry in body["shards"]:
        p = base / str(entry["name"])
        if not p.exists():
            raise ManifestMismatch(f"{p} is named by the manifest and absent")
        if verify:
            found = digest(p)
            if found != entry["sha256"]:
                raise ManifestMismatch(
                    f"{p.name} has changed since the manifest was written: "
                    f"sha256 {found[:12]}, recorded {str(entry['sha256'])[:12]}")
        paths.append(p)
    return paths


def rows(manifest_path: Path) -> int:
    """The record count the run declared, for a total that can be checked."""
    return int(read(manifest_path)["rows"])
