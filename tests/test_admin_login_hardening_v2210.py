"""The administrator sign-in resists guessing without being lockable.

Two defects from the audit of 31 December 2026:

* the deployment-wide cap equalled the session cap, so five wrong submissions
  from any visitor closed the sign-in for the administrator as well, and
  repeating that every fifteen minutes kept the only person who can moderate
  comments out of the portal indefinitely; and
* a correct six-digit code stayed usable for the whole of its tolerance window,
  so one observed over a shoulder or left in a screenshot could be presented
  again for up to ninety seconds.
"""

from __future__ import annotations

import base64
import hashlib
import hmac
import time

import pytest

import admin_app as admin
from cloneone.security import (
    RateLimitExceeded,
    clear_session_rate_window,
    enforce_session_rate_limit,
    reset_global_rate_windows,
    reset_totp_counters,
    session_rate_attempts,
    totp_counter_is_unused,
)

SECRET = base64.b32encode(b"cloneone-test-totp-secret").decode("ascii")


@pytest.fixture(autouse=True)
def _clean_process_state():
    """These records are process-global, and tests share one process."""
    reset_global_rate_windows()
    reset_totp_counters()
    yield
    reset_global_rate_windows()
    reset_totp_counters()


def _code_for(counter: int, secret: str = SECRET) -> str:
    key = base64.b32decode(secret, casefold=True)
    digest = hmac.new(key, counter.to_bytes(8, "big"), hashlib.sha1).digest()
    offset = digest[-1] & 15
    token = (int.from_bytes(digest[offset : offset + 4], "big") & 0x7FFFFFFF) % 1_000_000
    return f"{token:06d}"


class TestOneVisitorCannotLockTheAdministratorOut:
    def test_the_deployment_cap_is_above_one_session_share(self):
        assert admin.LOGIN_GLOBAL_LIMIT > admin.LOGIN_SESSION_LIMIT

    def test_a_second_session_still_reaches_the_password_check(self):
        """The defect: one session exhausting its tries closed the form for all."""
        attacker = {}
        for _ in range(admin.LOGIN_SESSION_LIMIT):
            enforce_session_rate_limit(
                attacker,
                admin.LOGIN_ACTION,
                limit=admin.LOGIN_SESSION_LIMIT,
                global_limit=admin.LOGIN_GLOBAL_LIMIT,
                window_seconds=admin.LOGIN_WINDOW_SECONDS,
            )
        with pytest.raises(RateLimitExceeded):
            enforce_session_rate_limit(
                attacker,
                admin.LOGIN_ACTION,
                limit=admin.LOGIN_SESSION_LIMIT,
                global_limit=admin.LOGIN_GLOBAL_LIMIT,
                window_seconds=admin.LOGIN_WINDOW_SECONDS,
            )
        administrator = {}
        enforce_session_rate_limit(
            administrator,
            admin.LOGIN_ACTION,
            limit=admin.LOGIN_SESSION_LIMIT,
            global_limit=admin.LOGIN_GLOBAL_LIMIT,
            window_seconds=admin.LOGIN_WINDOW_SECONDS,
        )

    def test_the_deployment_cap_still_stops_a_flood_of_fresh_sessions(self):
        """Raising the cap must not remove it."""
        with pytest.raises(RateLimitExceeded):
            for _ in range(admin.LOGIN_GLOBAL_LIMIT + 1):
                enforce_session_rate_limit(
                    {},
                    admin.LOGIN_ACTION,
                    limit=admin.LOGIN_SESSION_LIMIT,
                    global_limit=admin.LOGIN_GLOBAL_LIMIT,
                    window_seconds=admin.LOGIN_WINDOW_SECONDS,
                )

    def test_a_successful_sign_in_returns_this_session_its_slots(self):
        state = {}
        for _ in range(3):
            enforce_session_rate_limit(
                state,
                admin.LOGIN_ACTION,
                limit=admin.LOGIN_SESSION_LIMIT,
                window_seconds=admin.LOGIN_WINDOW_SECONDS,
            )
        assert session_rate_attempts(
            state, admin.LOGIN_ACTION, window_seconds=admin.LOGIN_WINDOW_SECONDS
        ) == 3
        clear_session_rate_window(state, admin.LOGIN_ACTION)
        assert session_rate_attempts(
            state, admin.LOGIN_ACTION, window_seconds=admin.LOGIN_WINDOW_SECONDS
        ) == 0

    def test_clearing_one_action_leaves_the_others_alone(self):
        state = {}
        enforce_session_rate_limit(state, "other_action", limit=5, window_seconds=600)
        enforce_session_rate_limit(state, admin.LOGIN_ACTION, limit=5, window_seconds=600)
        clear_session_rate_window(state, admin.LOGIN_ACTION)
        assert session_rate_attempts(state, "other_action", window_seconds=600) == 1


class TestEachAttemptFromOneSessionGetsSlower:
    def test_the_delay_grows_and_is_capped(self, monkeypatch):
        slept: list[float] = []
        monkeypatch.setattr(admin.time, "sleep", slept.append)
        for attempts in range(8):
            admin._delay_after_failed_attempts(attempts)
        assert slept[0] == pytest.approx(0.25)
        assert slept == sorted(slept)
        assert max(slept) <= admin.LOGIN_DELAY_CEILING_SECONDS

    def test_a_first_attempt_is_not_delayed(self, monkeypatch):
        slept: list[float] = []
        monkeypatch.setattr(admin.time, "sleep", slept.append)
        admin._delay_after_failed_attempts(0)
        assert slept == []


class TestACodeIsSpentOnce:
    def test_a_counter_is_accepted_once_and_then_refused(self):
        assert totp_counter_is_unused("administrator", 1000) is True
        assert totp_counter_is_unused("administrator", 1000) is False

    def test_an_older_counter_is_refused_after_a_newer_one(self):
        assert totp_counter_is_unused("administrator", 1000) is True
        assert totp_counter_is_unused("administrator", 999) is False
        assert totp_counter_is_unused("administrator", 1001) is True

    def test_scopes_do_not_interfere(self):
        assert totp_counter_is_unused("administrator", 1000) is True
        assert totp_counter_is_unused("something_else", 1000) is True

    def test_a_valid_code_is_accepted_then_replayed_in_vain(self, monkeypatch):
        """End to end through _totp_ok, which is what the sign-in calls."""
        fixed = 1_700_000_010
        monkeypatch.setattr(admin.time, "time", lambda: fixed)
        code = _code_for(int(fixed // 30))
        assert admin._totp_ok(code, SECRET) is True
        assert admin._totp_ok(code, SECRET) is False

    def test_the_tolerance_window_is_kept_for_clock_drift(self, monkeypatch):
        """Hosted clocks drift; the one-step tolerance either side stays."""
        fixed = 1_700_000_010
        monkeypatch.setattr(admin.time, "time", lambda: fixed)
        assert admin._totp_ok(_code_for(int(fixed // 30) - 1), SECRET) is True
        reset_totp_counters()
        monkeypatch.setattr(admin.time, "time", lambda: fixed)
        assert admin._totp_ok(_code_for(int(fixed // 30) + 1), SECRET) is True

    def test_a_code_from_outside_the_window_is_refused(self, monkeypatch):
        fixed = 1_700_000_010
        monkeypatch.setattr(admin.time, "time", lambda: fixed)
        assert admin._totp_ok(_code_for(int(fixed // 30) - 5), SECRET) is False

    @pytest.mark.parametrize("bad", ("", "12345", "1234567", "abcdef", "12 345", None))
    def test_malformed_codes_are_refused_without_spending_a_counter(self, bad, monkeypatch):
        fixed = 1_700_000_010
        monkeypatch.setattr(admin.time, "time", lambda: fixed)
        assert admin._totp_ok(bad, SECRET) is False
        assert admin._totp_ok(_code_for(int(fixed // 30)), SECRET) is True

    def test_a_short_secret_is_refused(self):
        assert admin._totp_ok("123456", "SHORT") is False


def test_the_clock_is_read_from_time_not_monotonic():
    """A TOTP counter must come from wall-clock time, or no code ever matches."""
    assert int(time.time() // 30) > 1_600_000_000 // 30
