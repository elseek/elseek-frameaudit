# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Lightweight sequence records and FASTA parsing.

A minimal, dependency-free sequence model, so that acquisition, alignment and
scoring exchange the same object without binding to Biopython.
"""

from __future__ import annotations

import re
import textwrap
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, Iterator, List

_WS = re.compile(r"\s+")


@dataclass
class SeqRecord:
    """A single protein sequence with an identifier and free-form metadata."""

    id: str
    seq: str
    description: str = ""
    meta: Dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.seq = _WS.sub("", self.seq).upper()

    def __len__(self) -> int:
        return len(self.seq)

    @property
    def ungapped(self) -> "SeqRecord":
        return SeqRecord(self.id, self.seq.replace("-", ""), self.description, dict(self.meta))


def parse_fasta(text: str) -> List[SeqRecord]:
    """Parse FASTA text into a list of :class:`SeqRecord`."""
    records: List[SeqRecord] = []
    header: str | None = None
    chunks: List[str] = []

    def flush() -> None:
        if header is None:
            return
        ident, _, desc = header.partition(" ")
        # Residue codes are upper-cased on the way in. Lower case in a FASTA
        # marks a soft-masked or unalignable region and names the same residue,
        # but every table in this package is keyed on the upper-case code, so a
        # lower-case sequence would be read as a run of unknown codes: the
        # propensity scales would return their mean at each position, flattening
        # the profile, and the conservation statistics would count the column as
        # a gap. Some aligners emit lower case for part of their output.
        records.append(SeqRecord(id=ident, seq="".join(chunks).upper(),
                                 description=desc.strip()))

    for line in text.splitlines():
        if not line:
            continue
        if line[0] == ">":
            flush()
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line.strip())
    flush()
    return records


def read_fasta(path: str | Path) -> List[SeqRecord]:
    return parse_fasta(Path(path).read_text())


def write_fasta(records: Iterable[SeqRecord], path: str | Path, width: int = 60) -> None:
    lines: List[str] = []
    for rec in records:
        header = rec.id if not rec.description else f"{rec.id} {rec.description}"
        lines.append(f">{header}")
        lines.extend(textwrap.wrap(rec.seq, width) or [""])
    Path(path).write_text("\n".join(lines) + "\n")


def fasta_string(records: Iterable[SeqRecord], width: int = 60) -> str:
    out: List[str] = []
    for rec in records:
        header = rec.id if not rec.description else f"{rec.id} {rec.description}"
        out.append(f">{header}")
        out.extend(textwrap.wrap(rec.seq, width) or [""])
    return "\n".join(out) + "\n"


def dedupe(records: Iterable[SeqRecord]) -> List[SeqRecord]:
    """Collapse exact-duplicate sequences, keeping the first identifier seen."""
    seen: Dict[str, SeqRecord] = {}
    for rec in records:
        key = rec.seq
        if key not in seen:
            seen[key] = rec
    return list(seen.values())


def iter_fasta(path: str | Path) -> Iterator[SeqRecord]:
    yield from read_fasta(path)
