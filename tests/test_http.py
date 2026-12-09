# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The one place outbound traffic goes through, tested without a network.

Every retry decision this helper makes has a cost attached: retrying a policy
denial is impolite to the operator of a proxy that has already said no, and not
retrying a truncated transfer silently shortens a downloaded proteome and so
every count derived from it.
"""

from __future__ import annotations

from typing import List

import pytest
import requests

from episieve import http
from episieve.acquire import ncbi


class _Resp:
    def __init__(self, status: int = 200, text: str = "ok"):
        self.status_code = status
        self.text = text

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}", response=self)


class _FakeSession:
    """Returns the queued outcomes in order, recording what was asked."""

    def __init__(self, outcomes):
        self.outcomes = list(outcomes)
        self.calls: List[tuple] = []
        self.headers = {}

    def request(self, method, url, **kw):
        self.calls.append((method, url))
        outcome = self.outcomes.pop(0)
        if isinstance(outcome, Exception):
            raise outcome
        return outcome


@pytest.fixture
def no_sleep(monkeypatch):
    waits: List[float] = []
    monkeypatch.setattr(http.time, "sleep", waits.append)
    return waits


def _install(monkeypatch, outcomes) -> _FakeSession:
    fake = _FakeSession(outcomes)
    monkeypatch.setattr(http, "session", lambda: fake)
    return fake


def test_a_rate_limit_is_retried_and_then_succeeds(monkeypatch, no_sleep):
    fake = _install(monkeypatch, [_Resp(429), _Resp(200, "payload")])
    resp = http.get("https://example.org/x")
    assert resp.text == "payload"
    assert len(fake.calls) == 2
    assert no_sleep == [1.5]


def test_a_server_error_is_retried_with_growing_waits(monkeypatch, no_sleep):
    fake = _install(monkeypatch, [_Resp(503), _Resp(502), _Resp(200)])
    http.get("https://example.org/x")
    assert len(fake.calls) == 3
    assert no_sleep == [1.5, 3.0]


def test_a_truncated_transfer_is_retried(monkeypatch, no_sleep):
    # A partial FASTA parses cleanly and would shrink every count taken from it.
    fake = _install(monkeypatch,
                    [requests.exceptions.ChunkedEncodingError("reset"), _Resp(200)])
    http.get("https://example.org/proteome.fasta")
    assert len(fake.calls) == 2


def test_a_policy_denial_is_not_retried(monkeypatch, no_sleep):
    # 403 and 407 from an egress proxy are answers, not transient failures.
    for status in (403, 407):
        fake = _install(monkeypatch, [_Resp(status)])
        with pytest.raises(requests.HTTPError):
            http.get("https://blocked.example.org/x")
        assert len(fake.calls) == 1
    assert no_sleep == []


def test_a_missing_resource_is_not_retried(monkeypatch, no_sleep):
    fake = _install(monkeypatch, [_Resp(404)])
    with pytest.raises(requests.HTTPError):
        http.get("https://example.org/gone")
    assert len(fake.calls) == 1


def test_persistent_failure_reports_how_many_attempts_were_made(monkeypatch, no_sleep):
    fake = _install(monkeypatch, [_Resp(500)] * 3)
    with pytest.raises(RuntimeError, match="after 3 attempts"):
        http.get("https://example.org/x", retries=2)
    assert len(fake.calls) == 3


def test_the_user_agent_identifies_the_tool_and_nothing_else():
    # Outbound requests must not carry anything about whoever is running them.
    agent = http.DEFAULT_USER_AGENT
    assert agent.startswith("EpiSieve/")
    assert "@" not in agent


def test_the_entrez_contact_is_an_organisation_not_a_person():
    # NCBI asks automated clients to identify themselves and wants an address
    # it can reach if a run misbehaves, so the tool gives its maintainer's
    # role address. What it must never give is the address of whoever happens
    # to be running it, which is not NCBI's business.
    params = ncbi._common_params(None)
    assert params["tool"] == "episieve"
    assert params["email"] == "contact@elseek.bio"
    assert not params["email"].startswith(("k.lee@", "kwangkook"))
    assert "api_key" not in params


def test_an_api_key_is_passed_but_not_defaulted(monkeypatch):
    monkeypatch.delenv("NCBI_API_KEY", raising=False)
    assert "api_key" not in ncbi._common_params(None)
    assert ncbi._common_params("abc123")["api_key"] == "abc123"
    monkeypatch.setenv("NCBI_API_KEY", "fromenv")
    assert ncbi._common_params(None)["api_key"] == "fromenv"
