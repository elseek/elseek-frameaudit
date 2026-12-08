# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Known antibody-escape positions, as a constraint on candidate epitopes.

The composite score treats conservation as one weighted term among four, which
makes it a proxy: a position is judged risky because the homologue alignment
shows variation there. For most of a viral glycoprotein that is the only
evidence available, but for the handful of antigens people have studied hard
there is something better. IEDB's discontinuous B-cell records that cite no PDB
entry are not footprints; they are the output of alanine scans, escape
selections and mutagenesis panels, and each names a position at which
substitution was found to change antibody binding. That is a direct measurement
of the thing conservation only approximates.

The benchmark in docs/BENCHMARK.md is what motivates using them as a filter.
Pooled over four antigens, the default shortlist is *enriched* in
escape-annotated positions relative to windows drawn anywhere on the same
chain, by a factor of 1.35, and most of that enrichment survives matching on
accessibility. The reason is not subtle: escape mapping and this tool both aim
at the exposed, protruding, immunogenic surface, and a 0.30 weight on
conservation does not pull a candidate off an antigenic loop. Nor does a hard
conservation floor reliably help, because escape substitutions are rare
variants that a few hundred homologues cannot resolve.

So the filter here does not improve on the proxy; it replaces it where a
measurement exists. Two things follow, and both are stated in the report. A run
that filters on these records cannot be validated against them -- that would be
circular, and the escape benchmark is therefore always reported for the
unfiltered shortlist. And an antigen with no records is not a safe antigen: it
is an unstudied one, so the filter is reported as inapplicable rather than
passed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from . import iedb

# A candidate is dropped when more than this fraction of its residues are
# escape-annotated. Zero is the strictest reading and is available, but it is
# not the default: on SARS-CoV-2 spike, where 445 of 1273 positions carry an
# annotation, demanding none empties the shortlist outright, and one annotated
# position inside a fifteen-residue peptide does not make the peptide
# escapable. One position in six keeps 4 of 12 spike candidates, 2 of 6
# influenza A haemagglutinin candidates and 16 of 18 OC43 spike candidates,
# and brings the annotated density of what survives to between a tenth and a
# fifth of the density of accessibility-matched windows on all three. The cost
# on a heavily mapped antigen is most of the shortlist, which is why the filter
# is opt-in and why the count it removed is reported rather than absorbed.
DEFAULT_MAX_FRACTION = 1.0 / 6.0


@dataclass
class EscapeSites:
    """Positions on one antigen at which escape was reported."""

    uniprot: str
    length: int
    positions: Set[int] = field(default_factory=set)
    n_records: int = 0
    n_shifted: int = 0
    n_discarded: int = 0
    max_fraction: float = DEFAULT_MAX_FRACTION

    @property
    def available(self) -> bool:
        return bool(self.positions)

    def fraction(self, start: int, end: int) -> float:
        """Share of a region's residues that carry an annotation."""
        if end < start:
            return 0.0
        n = sum(1 for p in range(start, end + 1) if p in self.positions)
        return n / (end - start + 1)

    def count(self, start: int, end: int) -> int:
        return sum(1 for p in range(start, end + 1) if p in self.positions)

    def excludes(self, start: int, end: int) -> bool:
        return self.fraction(start, end) > self.max_fraction

    def summary(self) -> str:
        if not self.available:
            return (f"no escape or mutagenesis record maps onto {self.uniprot}; "
                    "the filter is inapplicable, which means the antigen is "
                    "unstudied rather than safe")
        return (f"{len(self.positions)} escape-annotated position(s) of "
                f"{self.length} from {self.n_records} record(s) "
                f"({self.n_shifted} renumbered, {self.n_discarded} discarded "
                f"as unmappable); a candidate is dropped above "
                f"{self.max_fraction:.0%} annotated residues")


def sites_from_rows(sequence: str, rows: Sequence[Dict[str, object]],
                    uniprot: str = "", *,
                    max_fraction: float = DEFAULT_MAX_FRACTION) -> EscapeSites:
    """Collect escape-annotated positions from raw IEDB records.

    Only records that cite no PDB entry are read, so an antibody footprint from
    a solved complex -- which says where an antibody reached, not that the
    virus can afford to change there -- never enters the filter.
    """
    out = EscapeSites(uniprot=uniprot, length=len(sequence),
                      max_fraction=max_fraction)
    for row in rows:
        if iedb.has_structure(row) or not iedb.is_positive(row):
            continue
        tokens = iedb.residue_tokens(row)
        if not tokens:
            continue
        offset, agreement = iedb.best_offset(tokens, sequence)
        if agreement < iedb.MIN_AGREEMENT:
            out.n_discarded += 1
            continue
        kept = [pos + offset for aa, pos in tokens
                if 1 <= pos + offset <= out.length
                and sequence[pos + offset - 1] == aa]
        if not kept:
            out.n_discarded += 1
            continue
        if offset:
            out.n_shifted += 1
        out.positions.update(kept)
        out.n_records += 1
    return out


def fetch_sites(uniprot: str, sequence: str, *,
                cache_dir: Optional[Path] = None,
                limit: int = 8000,
                max_fraction: float = DEFAULT_MAX_FRACTION) -> EscapeSites:
    """Escape-annotated positions for an antigen, or an empty, usable holder.

    An antigen IEDB knows nothing about is not an error: the holder returned
    reports itself as unavailable and filters nothing, so a panel screen is not
    cut short by the one antigen nobody has mapped.
    """
    try:
        rows = iedb.fetch_discontinuous(uniprot, limit=limit,
                                        cache_dir=cache_dir)
    except Exception:
        return EscapeSites(uniprot=uniprot, length=len(sequence),
                           max_fraction=max_fraction)
    return sites_from_rows(sequence, rows, uniprot, max_fraction=max_fraction)


def partition(regions: Sequence, sites: EscapeSites) -> Tuple[List, List]:
    """Split candidate regions into those kept and those the filter drops."""
    if not sites.available:
        return list(regions), []
    keep, drop = [], []
    for reg in regions:
        (drop if sites.excludes(int(reg.start), int(reg.end)) else keep).append(reg)
    return keep, drop
