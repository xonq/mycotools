#! /usr/bin/env python3
"""JGI session token validation. The Data Portal search endpoint serves public
listings and answers 200 to an expired token, so it cannot validate one: an
expired JWT must be caught by its `exp` claim, and a revoked one by the
Keycloak userinfo endpoint. No test touches the network."""
import base64
import datetime
import json

import pytest

from mycotools.download import jgi

UTC = datetime.timezone.utc


def _jwt(exp):
    enc = lambda d: base64.urlsafe_b64encode(json.dumps(d).encode()).rstrip(b"=").decode()
    return f"{enc({'alg': 'RS256', 'typ': 'JWT'})}.{enc({'exp': exp})}.c2ln"


def _in(hours):
    return int((datetime.datetime.now(UTC) + datetime.timedelta(hours=hours)).timestamp())


class _Resp:
    def __init__(self, status, headers=None):
        self.status_code, self.headers = status, headers or {}


@pytest.fixture
def calls(monkeypatch):
    """Record requests.get calls; reply with the queued status codes."""
    record = {"urls": [], "replies": []}

    def fake_get(url, params=None, headers=None, timeout=None):
        record["urls"].append(url)
        return record["replies"].pop(0)

    monkeypatch.setattr(jgi.requests, "get", fake_get)
    monkeypatch.setattr(jgi.time, "sleep", lambda s: None)
    return record


def test_token_expiry_reads_the_exp_claim():
    exp = _in(5)
    assert jgi.jgi_token_expiry("Bearer " + _jwt(exp)) == datetime.datetime.fromtimestamp(exp, UTC)
    assert jgi.jgi_token_expiry("/api/sessions/deadbeef") is None
    assert jgi.jgi_token_expiry("a.%%%.c") is None
    assert jgi.jgi_token_expiry(None) is None


def test_expired_jwt_is_rejected_offline(calls):
    with pytest.raises(SystemExit) as exit_info:
        jgi.validate_jgi_token(_jwt(_in(-1)))
    assert exit_info.value.code == 100
    assert calls["urls"] == []


def test_revoked_jwt_is_rejected_by_userinfo(calls):
    calls["replies"] = [_Resp(401, {"www-authenticate": 'error_description="Token verification failed"'})]
    with pytest.raises(SystemExit) as exit_info:
        jgi.validate_jgi_token(_jwt(_in(5)))
    assert exit_info.value.code == 100
    assert calls["urls"] == [jgi.USERINFO_URL]


def test_live_jwt_is_accepted_and_returns_its_expiry(calls):
    exp = _in(5)
    calls["replies"] = [_Resp(503), _Resp(200)]  # a transient error is retried
    assert jgi.validate_jgi_token(_jwt(exp)) == datetime.datetime.fromtimestamp(exp, UTC)
    assert calls["urls"] == [jgi.USERINFO_URL] * 2


def test_short_lived_jwt_warns(calls, caplog):
    calls["replies"] = [_Resp(200)]
    with caplog.at_level("WARNING"):
        jgi.validate_jgi_token(_jwt(_in(0.5)))
    assert "consider a fresh token" in caplog.text


def test_non_jwt_token_falls_back_to_the_search_endpoint(calls, caplog):
    calls["replies"] = [_Resp(200)]
    with caplog.at_level("WARNING"):
        assert jgi.validate_jgi_token("/api/sessions/deadbeef") is None
    assert calls["urls"] == [jgi.SEARCH_URL]
    assert "cannot be verified" in caplog.text


def test_api_login_validates_before_building_a_session(calls):
    with pytest.raises(SystemExit):
        jgi.jgi_api_login(_jwt(_in(-1)))
    calls["replies"] = [_Resp(200)]
    session, token = jgi.jgi_api_login("Bearer " + _jwt(_in(5)))
    assert session.headers["Authorization"] == "Bearer " + token
