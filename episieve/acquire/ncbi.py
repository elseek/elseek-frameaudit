# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Sequence acquisition from NCBI via the Entrez E-utilities.

Two access patterns are supported:

* :func:`fetch_accessions` retrieves specific protein records, used to pull a
  reference antigen as the coordinate frame.
* :func:`harvest` runs esearch + efetch to collect a representative set of
  homologues of an antigen for conservation analysis.

An NCBI API key (``--ncbi-api-key`` / ``NCBI_API_KEY``) raises the rate limit
from 3 to 10 requests/s and is passed through automatically when present.
"""

from __future__ import annotations

import json
import re

import os
import time
from pathlib import Path
from typing import Dict, List, Optional

from .. import http
from ..seqio import SeqRecord, parse_fasta

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def _common_params(api_key: Optional[str]) -> dict:
    # NCBI asks an automated client for an address it can reach if a run
    # misbehaves, so this is the maintaining organisation's role address
    # and not the person running the tool, whose address is not sent.
    params = {"tool": "episieve", "email": "contact@elseek.bio"}
    key = api_key or os.environ.get("NCBI_API_KEY")
    if key:
        params["api_key"] = key
    return params


def _pause(api_key: Optional[str]) -> None:
    # Stay within NCBI's rate limits: 10/s with a key, 3/s without.
    time.sleep(0.11 if (api_key or os.environ.get("NCBI_API_KEY")) else 0.34)


def fetch_accessions(
    accessions: List[str], *, api_key: Optional[str] = None, batch: int = 150
) -> List[SeqRecord]:
    """Fetch protein records for a list of accessions, in batches."""
    records: List[SeqRecord] = []
    for i in range(0, len(accessions), batch):
        chunk = accessions[i : i + batch]
        params = _common_params(api_key)
        params.update(
            {"db": "protein", "id": ",".join(chunk), "rettype": "fasta", "retmode": "text"}
        )
        resp = http.get(f"{EUTILS}/efetch.fcgi", params=params)
        records.extend(parse_fasta(resp.text))
        _pause(api_key)
    return records


def esearch(term: str, *, retmax: int = 500, api_key: Optional[str] = None) -> List[str]:
    """Return UIDs matching an Entrez protein query (relevance-sorted)."""
    params = _common_params(api_key)
    params.update(
        {"db": "protein", "term": term, "retmax": str(retmax),
         "retmode": "json", "sort": "relevance"}
    )
    resp = http.get(f"{EUTILS}/esearch.fcgi", params=params)
    data = resp.json()
    return data.get("esearchresult", {}).get("idlist", [])


def efetch_uids(uids: List[str], *, api_key: Optional[str] = None, batch: int = 150) -> List[SeqRecord]:
    records: List[SeqRecord] = []
    for i in range(0, len(uids), batch):
        chunk = uids[i : i + batch]
        params = _common_params(api_key)
        params.update({"db": "protein", "id": ",".join(chunk),
                       "rettype": "fasta", "retmode": "text"})
        resp = http.post(f"{EUTILS}/efetch.fcgi", data=params)
        records.extend(parse_fasta(resp.text))
        _pause(api_key)
    return records


def harvest(
    term: str,
    *,
    retmax: int = 500,
    min_len: int = 0,
    max_len: int = 0,
    api_key: Optional[str] = None,
) -> List[SeqRecord]:
    """Search and download homologues for an antigen, with optional length
    gating to discard partial sequences and spurious hits."""
    uids = esearch(term, retmax=retmax, api_key=api_key)
    if not uids:
        return []
    records = efetch_uids(uids, api_key=api_key)
    if min_len or max_len:
        records = [
            r for r in records
            if (not min_len or len(r) >= min_len) and (not max_len or len(r) <= max_len)
        ]
    return records


_COLLECTION_DATE = re.compile(r'/collection_date="([^"]+)"')
_ACCESSION = re.compile(r"^ACCESSION\s+(\S+)", re.M)


DATE_CACHE = "genpept_dates.json"


def _load_date_cache(cache_dir: Optional[Path]) -> Dict[str, Optional[str]]:
    if cache_dir is None:
        return {}
    path = Path(cache_dir) / DATE_CACHE
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text())
    except ValueError:
        return {}
    return data if isinstance(data, dict) else {}


def _save_date_cache(cache_dir: Optional[Path],
                     table: Dict[str, Optional[str]]) -> None:
    if cache_dir is None:
        return
    path = Path(cache_dir) / DATE_CACHE
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(table, sort_keys=True))
    tmp.replace(path)


def fetch_collection_dates(accessions: List[str], *, api_key: Optional[str] = None,
                           batch: int = 100,
                           cache_dir: Optional[Path] = None) -> Dict[str, str]:
    """Collection dates for protein accessions, from the GenPept source feature.

    The FASTA records used elsewhere carry no date, so the flat file is fetched
    and its ``/collection_date`` qualifier read. Not every record has one;
    accessions without a date are simply absent from the result, and callers
    must treat temporal analysis as unavailable rather than assume a date.

    Submission dates are deliberately not used as a substitute. A 2021
    submission of a 2013 isolate would place that strain in the wrong cohort
    and attribute drift to the wrong period.

    A record's collection date does not change, so the answer is cached on
    disk when a cache directory is given, and only accessions never asked
    about before are fetched. The cache stores a null for an accession that
    was fetched and carries no date, because "no date" and "not yet asked"
    lead to different behaviour and conflating them would make the cache
    re-fetch the dateless majority of some harvests on every run. These flat
    files are the heaviest request the pipeline makes, a few hundred
    kilobytes per hundred accessions against a few kilobytes for the same
    records as FASTA, so without the cache a re-run of the catalogue spends
    most of its time re-reading dates it already knew.
    """
    # GenPept's ACCESSION line carries no version suffix, so the cache and the
    # result are both keyed on the unversioned accession, which is what the
    # flat file returns and what the caller already matches on. Keying the
    # cache on the versioned id the FASTA records carry would make every
    # lookup miss, which costs more than the fetch it was meant to save: the
    # dates would be re-read every run and none of them would be found.
    clean = [a.split()[0] for a in accessions if a]
    base = {a: a.split(".")[0] for a in clean}
    table = _load_date_cache(cache_dir)
    unknown = [a for a in dict.fromkeys(clean) if base[a] not in table]

    fetched: Dict[str, Optional[str]] = {}
    for i in range(0, len(unknown), batch):
        chunk = unknown[i:i + batch]
        params = _common_params(api_key)
        params.update({"db": "protein", "id": ",".join(chunk),
                       "rettype": "gp", "retmode": "text"})
        # A failure here is reported, not swallowed: silently returning no
        # dates would make temporal analysis look merely unavailable when the
        # request was actually broken.
        text = http.get(f"{EUTILS}/efetch.fcgi", params=params, timeout=180).text
        for block in text.split("\n//"):
            acc = _ACCESSION.search(block)
            date = _COLLECTION_DATE.search(block)
            if acc:
                fetched[acc.group(1)] = date.group(1) if date else None
        # An accession NCBI did not mention is left unknown rather than
        # recorded as dateless, so a truncated response cannot freeze a
        # record as undatable for every later run.

    if fetched:
        table.update(fetched)
        _save_date_cache(cache_dir, table)

    return {base[a]: table[base[a]] for a in clean if table.get(base[a])}
