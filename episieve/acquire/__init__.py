# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Acquisition orchestration: turn a catalogue entry into sequences.

:func:`acquire_antigen` fetches the reference protein (coordinate frame) and a
set of homologues for conservation analysis, from NCBI or UniProt, with a
simple on-disk FASTA cache so repeated runs do not re-hit the servers.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

from ..catalog import Antigen, Virus, entrez_term
from ..seqio import SeqRecord, dedupe, read_fasta, write_fasta
from . import ncbi, uniprot


@dataclass
class AntigenSequences:
    virus: Virus
    antigen: Antigen
    reference: SeqRecord
    homologues: List[SeqRecord]
    provider: str

    @property
    def n_homologues(self) -> int:
        return len(self.homologues)


def _cache_path(cache_dir: Optional[Path], virus: Virus, antigen: Antigen,
                kind: str, tag: str = "") -> Optional[Path]:
    """Path of one cached FASTA.

    The settings that change what is fetched are part of the file name. Keying
    only on virus, antigen and kind would serve a set harvested at a smaller
    ``retmax``, or from a different provider, back to a later run that asked for
    more, and the run would report the stale depth as though it were current.
    """
    if cache_dir is None:
        return None
    cache_dir.mkdir(parents=True, exist_ok=True)
    suffix = f"_{tag}" if tag else ""
    return cache_dir / f"{virus.key}_{antigen.gene}_{kind}{suffix}.fasta"


def harvest_tag(provider: str, retmax: int, length_tolerance: float,
                refseq_only: bool = False) -> str:
    """The part of a cached harvest's file name that records how it was taken.

    The length constraint is part of what is fetched, not only of what is kept,
    so ``slen`` is in the tag: a harvest taken before the constraint was
    imposed must not be served to a run that asks for one taken with it.
    """
    tag = f"{provider}-n{retmax}-t{int(round(length_tolerance * 100))}-slen"
    return tag + "-refseq" if refseq_only else tag


def _load_or(path: Optional[Path]) -> Optional[List[SeqRecord]]:
    if path and path.exists():
        return read_fasta(path)
    return None


def acquire_antigen(
    virus: Virus,
    antigen: Antigen,
    *,
    provider: str = "ncbi",
    retmax: int = 400,
    refseq_only: bool = False,
    length_tolerance: float = 0.25,
    api_key: Optional[str] = None,
    cache_dir: Optional[Path] = None,
) -> AntigenSequences:
    # --- reference sequence (coordinate frame) ---------------------------
    ref_path = _cache_path(cache_dir, virus, antigen, "ref")
    ref_records = _load_or(ref_path)
    if ref_records is None:
        if provider == "uniprot":
            ref_records = uniprot.fetch_accessions([antigen.reference])
        else:
            ref_records = ncbi.fetch_accessions([antigen.reference], api_key=api_key)
        if ref_path and ref_records:
            write_fasta(ref_records, ref_path)
    if not ref_records:
        raise RuntimeError(
            f"could not fetch reference {antigen.reference} for {virus.key}/{antigen.gene}"
        )
    reference = ref_records[0]
    reference.meta["role"] = "reference"

    # --- homologues for conservation -------------------------------------
    ref_len = len(reference)
    min_len = int(ref_len * (1 - length_tolerance)) if ref_len else 0
    max_len = int(ref_len * (1 + length_tolerance)) if ref_len else 0

    tag = harvest_tag(provider, retmax, length_tolerance, refseq_only)
    hom_path = _cache_path(cache_dir, virus, antigen, "homologues", tag)
    homologues = _load_or(hom_path)
    if homologues is None:
        if provider == "uniprot":
            query = f'organism_name:"{virus.organism}" AND protein_name:"{antigen.name}"'
            if min_len and max_len:
                query += f" AND length:[{min_len} TO {max_len}]"
            if refseq_only:
                query += " AND reviewed:true"
            homologues = uniprot.harvest(query, retmax=retmax)
            homologues = [h for h in homologues if min_len <= len(h) <= max_len]
        else:
            term = entrez_term(virus, antigen, refseq_only=refseq_only,
                                min_len=min_len, max_len=max_len)
            homologues = ncbi.harvest(
                term, retmax=retmax, min_len=min_len, max_len=max_len, api_key=api_key
            )
        homologues = dedupe(homologues)
        if hom_path and homologues:
            write_fasta(homologues, hom_path)

    # Guarantee the reference is part of the alignment set, and that it is
    # there under the accession the catalogue names. Testing the sequence alone
    # is not enough: a harvest routinely returns the same molecule under a
    # second accession, and then no record carries the reference identifier, so
    # the alignment takes its frame from whichever record happens to come first
    # and every reported position is numbered against that accession instead of
    # the stated one. Where the reference sequence is already present it is the
    # duplicate that gives way, which leaves the alignment depth unchanged.
    if reference.id not in {h.id for h in homologues}:
        homologues = [reference] + [h for h in homologues if h.seq != reference.seq]

    return AntigenSequences(
        virus=virus, antigen=antigen, reference=reference,
        homologues=homologues, provider=provider,
    )
