# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""IEDB Query API access shared by the benchmark and the escape filter.

Two consumers need the same records for opposite purposes. The benchmark reads
them as ground truth, to score tracks against; the escape filter reads them as
an input constraint, to keep candidate peptides off positions already known to
tolerate antibody-escaping substitution. Holding the query in one place keeps
the two from drifting apart, and makes clear that a run which filters on these
records cannot also be validated against them.

The records fetched here are IEDB's discontinuous B-cell epitopes: a
``structure_descriptions`` field listing residues as one-letter code plus
position, with ``pdb_ids`` naming the entry a footprint was read from. Whether
that field is populated is what separates the two populations -- a cited entry
means an antibody complex was solved and the listed residues are its contacts,
while an empty one means the residues were named by mutagenesis, alanine
scanning or escape selection.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from . import http

QUERY = "https://query-api.iedb.org/epitope_search"

SELECT = ("structure_id,structure_descriptions,qualitative_measures,"
          "receptor_names,pdb_ids,source_organism_names")

RESIDUE_TOKEN = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)$")

# IEDB positions are given in whatever numbering the submitting publication
# used, which for a glycoprotein is often the mature chain rather than the
# precursor. A single offset is searched for and applied per record; a record
# whose residues still disagree with the reference is discarded rather than
# forced.
OFFSET_SEARCH = 40
MIN_AGREEMENT = 0.8

POSITIVE_PREFIX = "Positive"


class IEDBUnavailable(RuntimeError):
    """IEDB holds nothing usable for this antigen."""


def fetch_discontinuous(uniprot: str, *, limit: int = 8000,
                        page: int = 1000,
                        cache_dir: Optional[Path] = None,
                        timeout: int = 180) -> List[Dict[str, object]]:
    """Raw discontinuous B-cell epitope records for a UniProt antigen."""
    cache: Optional[Path] = None
    if cache_dir is not None:
        cache_dir = Path(cache_dir)
        cache_dir.mkdir(parents=True, exist_ok=True)
        cache = cache_dir / f"iedb-contact-{uniprot}-n{limit}.json"
        if cache.exists():
            return json.loads(cache.read_text())

    rows: List[Dict[str, object]] = []
    offset = 0
    while offset < limit:
        take = min(page, limit - offset)
        query = (
            f"{QUERY}?parent_source_antigen_iris=cs.{{UNIPROT:{uniprot}}}"
            f"&structure_type=eq.Discontinuous peptide"
            f"&bcell_ids=not.is.null"
            f"&select={SELECT}&order=structure_id.asc"
            f"&offset={offset}&limit={take}"
        )
        batch = http.get(query, timeout=timeout).json()
        if not isinstance(batch, list) or not batch:
            break
        rows.extend(batch)
        if len(batch) < take:
            break
        offset += take
    if not rows:
        raise IEDBUnavailable(
            f"IEDB holds no antibody-contact epitope for {uniprot}")
    if cache is not None:
        cache.write_text(json.dumps(rows))
    return rows


def residue_tokens(row: Dict[str, object]) -> List[Tuple[str, int]]:
    """``(one-letter code, position)`` pairs named by one record."""
    out: List[Tuple[str, int]] = []
    descriptions = row.get("structure_descriptions") or []
    if isinstance(descriptions, str):
        descriptions = [descriptions]
    for text in descriptions:
        for token in str(text).split(","):
            m = RESIDUE_TOKEN.match(token.strip())
            if m:
                out.append((m.group(1), int(m.group(2))))
    return out


def best_offset(tokens: Sequence[Tuple[str, int]], sequence: str,
                *, search: int = OFFSET_SEARCH) -> Tuple[int, float]:
    """The numbering shift that best reconciles a record with the reference.

    Returns the offset and the fraction of residues it reconciles, so the
    caller applies its own agreement floor and counts what it discarded.
    """
    n = len(sequence)
    deltas = [0]
    for step in range(1, search + 1):
        deltas.extend((-step, step))
    best, best_ok = 0, -1
    for delta in deltas:
        ok = sum(1 for aa, pos in tokens
                 if 1 <= pos + delta <= n and sequence[pos + delta - 1] == aa)
        if ok > best_ok:
            best_ok, best = ok, delta
    return best, (best_ok / len(tokens) if tokens else 0.0)


def is_positive(row: Dict[str, object]) -> bool:
    """Whether any reported qualitative measure for a record is positive."""
    measures = [str(m) for m in (row.get("qualitative_measures") or [])]
    return any(m.startswith(POSITIVE_PREFIX) for m in measures)


def has_structure(row: Dict[str, object]) -> bool:
    """Whether a record cites the PDB entry its residues were read from."""
    return bool(row.get("pdb_ids") or [])
