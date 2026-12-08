# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Acquisition from UniProtKB via its REST API, and from the EBI mirror.

UniProt is used as a curated complement to NCBI: ``fetch_accessions`` pulls
specific entries (e.g. a reviewed reference antigen), while ``harvest`` runs a
query and pages through the results. Reviewed (Swiss-Prot) entries can be
preferred to keep conservation sets clean. ``entry_record`` returns one entry's
sequence together with the feature kinds the pipeline consumes, normalised so
that the endpoint it came from cannot be told apart downstream.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import List, Optional

from .. import http
from ..seqio import SeqRecord, parse_fasta

REST = "https://rest.uniprot.org/uniprotkb"
# The EBI Proteins API serves the same UniProtKB records: the same FASTA
# headers, and the same feature table under different key names. It is tried
# when UniProt's own endpoint does not answer, because an outage there
# otherwise takes two tiers with it. The structural tier goes because the
# accession's sequence is what the entry's residue numbering is checked
# against, so a run falls back to sequence propensity for every antigen while
# the coordinates it needed are available the whole time. The surface mask
# goes with it, which is worse: the mask is the set of residues a candidate
# may be called on and the set the propensity percentile is calibrated over,
# so the run does not merely lose an annotation, it reports different
# peptides.
EBI_PROTEINS = "https://www.ebi.ac.uk/proteins/api/proteins"


# Set once one of the two endpoints has failed in this process, so that a run
# fetching many accessions during an outage does not pay the full retry
# schedule of the dead endpoint for every one of them. The other is still tried
# if the preferred one fails, so this is an ordering, not an exclusion.
_PREFER_MIRROR = False


def entry_fasta(accession: str, *, timeout: int = 60) -> str:
    """FASTA text of one UniProtKB entry, from UniProt or the EBI mirror.

    Retries on the first endpoint are deliberately few: a second source makes
    waiting out the first one's backoff schedule pointless, and the two are
    different services, so one being unreachable says nothing about the other.
    """
    global _PREFER_MIRROR
    primary = (f"{EBI_PROTEINS}/{accession}", {"Accept": "text/x-fasta"}) \
        if _PREFER_MIRROR else (f"{REST}/{accession}.fasta", None)
    secondary = (f"{REST}/{accession}.fasta", None) \
        if _PREFER_MIRROR else (f"{EBI_PROTEINS}/{accession}",
                                {"Accept": "text/x-fasta"})
    try:
        return http.get(primary[0], headers=primary[1], timeout=timeout,
                        retries=1).text
    except Exception:
        text = http.get(secondary[0], headers=secondary[1], timeout=timeout).text
        _PREFER_MIRROR = not _PREFER_MIRROR
        return text


# The two endpoints answer with the same records under different key names,
# so a caller that reads one cannot read the other. These are the feature
# kinds the pipeline consumes, named here in a vocabulary of our own so that
# neither upstream spelling leaks into the modules that match on them.
_FEATURE_KINDS = {
    "signal": "signal", "Signal": "signal", "SIGNAL": "signal",
    "transmembrane": "transmembrane", "Transmembrane": "transmembrane",
    "TRANSMEM": "transmembrane",
    "topological domain": "topological domain",
    "Topological domain": "topological domain", "TOPO_DOM": "topological domain",
    "chain": "chain", "Chain": "chain", "CHAIN": "chain",
    "glycosylation": "glycosylation", "Glycosylation": "glycosylation",
    "CARBOHYD": "glycosylation",
    "intramembrane": "intramembrane", "Intramembrane": "intramembrane",
    "INTRAMEM": "intramembrane",
}


def _normalise_entry(data: dict, accession: str) -> dict:
    """One UniProtKB entry in a shape that does not depend on the endpoint.

    UniProt's own JSON nests the sequence under ``sequence.value`` and a
    feature's bounds under ``location.start.value``; the EBI Proteins API uses
    ``sequence.sequence`` and plain ``begin``/``end`` strings, and spells the
    feature kinds in the flat-file vocabulary (``TRANSMEM`` for
    ``Transmembrane``). Both are accepted here and nowhere else.
    """
    seq_block = data.get("sequence") or {}
    if isinstance(seq_block, str):                      # defensive: some mirrors
        sequence = seq_block
    else:
        sequence = seq_block.get("value") or seq_block.get("sequence") or ""
    if not sequence:
        raise ValueError(f"UniProt {accession} returned no sequence")

    features = []
    for feat in data.get("features") or []:
        kind = _FEATURE_KINDS.get(feat.get("type"))
        if kind is None:
            continue
        loc = feat.get("location") or {}
        start = (loc.get("start") or {}).get("value") if loc else None
        end = (loc.get("end") or {}).get("value") if loc else None
        if start is None:
            start, end = feat.get("begin"), feat.get("end")
        if start is None or end is None:
            continue
        try:
            start, end = int(start), int(end)
        except (TypeError, ValueError):
            continue        # an uncertain bound ("~120") is not a coordinate
        features.append({
            "kind": kind, "start": start, "end": end,
            "description": (feat.get("description") or ""),
        })
    return {"accession": accession, "sequence": sequence, "features": features}


def entry_record(accession: str, *, timeout: int = 60,
                 cache_dir: Optional[Path] = None,
                 allow_network: bool = True) -> dict:
    """A UniProtKB entry's sequence and features, mirrored and cached.

    The curated feature table is what tells the pipeline which residues are
    extracellular, and the heuristic that stands in for it when the fetch
    fails is not a near-equivalent: it changes the accessible mask, and with
    it the percentile the propensity threshold is calibrated on, so an outage
    silently moves the reported epitopes rather than merely annotating them
    less well. It is therefore fetched from either endpoint and cached on
    disk, so that a run with a cache cannot be demoted by a later outage.
    """
    global _PREFER_MIRROR
    path = (Path(cache_dir) / f"uniprot_entry_{accession}.json"
            if cache_dir is not None else None)
    if path is not None and path.exists() and path.stat().st_size > 32:
        try:
            return json.loads(path.read_text())
        except ValueError:
            pass                                 # a truncated write: re-fetch

    if not allow_network:
        raise RuntimeError(
            f"UniProt {accession} is not in {cache_dir} and the network is "
            "refused")

    uniprot = (f"{REST}/{accession}.json", None)
    mirror = (f"{EBI_PROTEINS}/{accession}", {"Accept": "application/json"})
    primary, secondary = (mirror, uniprot) if _PREFER_MIRROR else (uniprot, mirror)
    try:
        data = http.get(primary[0], headers=primary[1], timeout=timeout,
                        retries=1).json()
    except Exception:
        data = http.get(secondary[0], headers=secondary[1], timeout=timeout).json()
        _PREFER_MIRROR = not _PREFER_MIRROR

    record = _normalise_entry(data, accession)
    if path is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(record))
        tmp.replace(path)
    return record


def fetch_accessions(accessions: List[str]) -> List[SeqRecord]:
    records: List[SeqRecord] = []
    for acc in accessions:
        records.extend(parse_fasta(entry_fasta(acc)))
    return records


def harvest(
    query: str,
    *,
    retmax: int = 500,
    reviewed_only: bool = False,
    page_size: int = 250,
) -> List[SeqRecord]:
    """Stream a UniProt search as FASTA, following cursor pagination."""
    q = f"({query}) AND (reviewed:true)" if reviewed_only else query
    params = {"query": q, "format": "fasta", "size": str(min(page_size, 500))}
    url = f"{REST}/search"
    records: List[SeqRecord] = []
    while url and len(records) < retmax:
        resp = http.get(url, params=params)
        records.extend(parse_fasta(resp.text))
        url, params = _next_link(resp), None
    return records[:retmax]


def _next_link(resp) -> Optional[str]:
    link = resp.headers.get("Link", "")
    # UniProt paginates with an RFC-5988 Link header: <url>; rel="next".
    for part in link.split(","):
        if 'rel="next"' in part:
            return part[part.find("<") + 1 : part.find(">")]
    return None
