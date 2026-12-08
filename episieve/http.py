# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Thin HTTP helper with polite retry/backoff.

All outbound traffic (NCBI, UniProt, EBI, IEDB) goes through this helper, so
rate limiting, retries and the User-Agent are handled in one place.
"""

from __future__ import annotations

import time
from typing import Any, Dict, Optional

import requests

DEFAULT_TIMEOUT = 60
from . import __version__ as _VERSION

DEFAULT_USER_AGENT = f"EpiSieve/{_VERSION} (respiratory-virus antigen pipeline)"

_SESSION: Optional[requests.Session] = None


def session() -> requests.Session:
    global _SESSION
    if _SESSION is None:
        s = requests.Session()
        s.headers.update({"User-Agent": DEFAULT_USER_AGENT})
        _SESSION = s
    return _SESSION


def request(
    method: str,
    url: str,
    *,
    params: Optional[Dict[str, Any]] = None,
    data: Optional[Any] = None,
    json: Optional[Any] = None,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = DEFAULT_TIMEOUT,
    retries: int = 4,
    backoff: float = 1.5,
) -> requests.Response:
    """Perform an HTTP request, retrying transient failures.

    Retries cover connection errors, truncated responses and HTTP 429/5xx.
    Client errors other than 429 are raised immediately, because retrying them
    is pointless and, for a policy denial (403/407 from an egress proxy),
    impolite.

    A truncated transfer has to be retried rather than returned: a large
    streamed download, such as a whole proteome, is reset part-way often
    enough that a partial FASTA file would otherwise be parsed as if it were
    complete and silently shrink every downstream count.
    """
    last_exc: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            resp = session().request(
                method, url, params=params, data=data, json=json,
                headers=headers, timeout=timeout,
            )
            if resp.status_code == 429 or 500 <= resp.status_code < 600:
                raise _Retryable(f"HTTP {resp.status_code}")
            resp.raise_for_status()
            return resp
        except (_Retryable, requests.ConnectionError, requests.Timeout,
                requests.exceptions.ChunkedEncodingError) as exc:
            last_exc = exc
            if attempt < retries:
                time.sleep(backoff * (2 ** attempt))
            continue
    raise RuntimeError(f"request to {url} failed after {retries + 1} attempts: {last_exc}")


def get(url: str, **kw: Any) -> requests.Response:
    return request("GET", url, **kw)


def post(url: str, **kw: Any) -> requests.Response:
    return request("POST", url, **kw)


class _Retryable(Exception):
    pass
