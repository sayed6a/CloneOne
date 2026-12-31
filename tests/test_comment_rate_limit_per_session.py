"""The public comment limit of three counts one browser session, not everybody.

Finding 2 of docs/EXTERNAL_AUDIT_2026-12-22-PERPLEXITY.md: the limiter applied
the per-session threshold to the whole process as well, so three comments from
anyone closed the form for every visitor for ten minutes. The owner's decision
is that the three are per session.

A deployment-wide backstop is kept for the public form, far above any
legitimate use, because Streamlit session state resets with a new browser
session and would otherwise be the only thing holding a flood back. The admin
login keeps its deployment-wide cap, which is deliberate: it is what stops a
fresh session from being used to retry passwords.
"""

from __future__ import annotations

import pytest

from cloneone.security import (
    COMMENT_GLOBAL_LIMIT,
    COMMENT_SESSION_LIMIT,
    COMMENT_WINDOW_SECONDS,
    RateLimitExceeded,
    enforce_session_rate_limit,
    reset_global_rate_windows,
)


@pytest.fixture(autouse=True)
def _clear_global_windows():
    """Each test starts with an empty process-global window."""
    reset_global_rate_windows()
    yield
    reset_global_rate_windows()


def _comment(state, *, now):
    enforce_session_rate_limit(
        state,
        "public_comment_submission",
        limit=COMMENT_SESSION_LIMIT,
        global_limit=COMMENT_GLOBAL_LIMIT,
        window_seconds=COMMENT_WINDOW_SECONDS,
        now=now,
    )


def test_one_session_may_comment_up_to_its_limit():
    state = {}
    for index in range(COMMENT_SESSION_LIMIT):
        _comment(state, now=index)
    with pytest.raises(RateLimitExceeded) as caught:
        _comment(state, now=COMMENT_SESSION_LIMIT)
    assert "browser session" in str(caught.value)


def test_one_session_reaching_its_limit_leaves_other_visitors_alone():
    """The defect: a second visitor was turned away by the first visitor's three."""
    first = {}
    for index in range(COMMENT_SESSION_LIMIT):
        _comment(first, now=index)

    second = {}
    _comment(second, now=COMMENT_SESSION_LIMIT)
    third = {}
    _comment(third, now=COMMENT_SESSION_LIMIT + 1)


def test_the_session_window_still_expires():
    state = {}
    for index in range(COMMENT_SESSION_LIMIT):
        _comment(state, now=index)
    _comment(state, now=COMMENT_WINDOW_SECONDS + 1)


def test_the_deployment_backstop_is_far_above_one_session():
    assert COMMENT_GLOBAL_LIMIT > COMMENT_SESSION_LIMIT * 10


def test_the_deployment_backstop_still_stops_a_flood():
    """Many fresh sessions are held back once the backstop is reached."""
    for index in range(COMMENT_GLOBAL_LIMIT):
        _comment({}, now=index)
    with pytest.raises(RateLimitExceeded) as caught:
        _comment({}, now=COMMENT_GLOBAL_LIMIT)
    assert "deployment" in str(caught.value)


def test_no_global_limit_means_sessions_are_independent():
    """The default is per-session only; a caller asks for a global cap."""
    for index in range(50):
        enforce_session_rate_limit(
            {}, "unlimited_action", limit=1, window_seconds=600, now=index
        )


def test_admin_login_keeps_its_deployment_wide_cap():
    """Unchanged behaviour: a fresh session may not retry a password limit."""
    first_session = {}
    enforce_session_rate_limit(
        first_session,
        "admin_login_attempt",
        limit=2,
        global_limit=2,
        window_seconds=60,
        now=0,
    )
    enforce_session_rate_limit(
        first_session,
        "admin_login_attempt",
        limit=2,
        global_limit=2,
        window_seconds=60,
        now=1,
    )
    with pytest.raises(RateLimitExceeded):
        enforce_session_rate_limit(
            {}, "admin_login_attempt", limit=2, global_limit=2, window_seconds=60, now=2
        )


def test_a_global_limit_below_the_session_limit_is_refused():
    with pytest.raises(ValueError):
        enforce_session_rate_limit(
            {}, "public_comment_submission", limit=5, global_limit=2, window_seconds=60
        )


def test_admin_sign_in_really_asks_for_a_deployment_wide_cap(monkeypatch):
    """Guard the wiring, not the source text: drive _login() and read the call.

    The limiter now applies a global cap only when one is asked for, so the
    administrator sign-in losing its ``global_limit`` would quietly become
    per-session, and a fresh browser session would be a way to go on trying
    passwords.
    """
    import importlib.util
    from contextlib import contextmanager
    from pathlib import Path
    from types import SimpleNamespace

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "cloneone_admin_app_rate_limit_test", root / "admin_app.py"
    )
    admin = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(admin)

    @contextmanager
    def _form(_name):
        yield

    calls = []
    monkeypatch.setattr(admin, "_configured", lambda: True)
    monkeypatch.setattr(
        admin, "enforce_session_rate_limit", lambda *a, **k: calls.append(k)
    )
    monkeypatch.setattr(
        admin,
        "st",
        SimpleNamespace(
            title=lambda *a, **k: None,
            error=lambda *a, **k: None,
            form=_form,
            text_input=lambda *a, **k: "",
            form_submit_button=lambda *a, **k: True,
            session_state={},
            rerun=lambda: None,
        ),
    )

    admin._login()

    assert calls, "sign-in did not apply a rate limit at all"
    assert calls[0].get("global_limit"), (
        "the administrator sign-in must keep its deployment-wide cap"
    )
    # The cap has to exist, and it has to be higher than one session's share.
    # Equal numbers, which is what this assertion required until the audit of
    # 31 December 2026, meant five wrong submissions from any visitor closed the
    # sign-in for the administrator too.
    assert calls[0]["global_limit"] > calls[0]["limit"], (
        "a deployment-wide cap equal to the session limit lets one visitor "
        "lock the administrator out"
    )
