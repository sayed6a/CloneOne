"""Deploy separately from the public CloneOne app (for example, admin.cloneone.de)."""

from __future__ import annotations

import base64
import hashlib
import hmac
import os
import time

import pandas as pd
import streamlit as st

from cloneone.operations import deployment_readiness, safe_dashboard_links
from cloneone.security import (
    RateLimitExceeded,
    clear_session_rate_window,
    enforce_session_rate_limit,
    security_event,
    session_rate_attempts,
    totp_counter_is_unused,
)
from cloneone.support_comments import (
    CommentServiceError,
    admin_comments,
    moderate_comment,
    pending_count,
)

AUTH_KEY = "cloneone_admin_authenticated_v2161"
AUTH_STARTED_KEY = "cloneone_admin_auth_started_v2162"
AUTH_ACTIVITY_KEY = "cloneone_admin_auth_activity_v2162"
IDLE_TIMEOUT_SECONDS = 15 * 60
ABSOLUTE_TIMEOUT_SECONDS = 8 * 60 * 60
LOGIN_ACTION = "admin_login_attempt"
LOGIN_WINDOW_SECONDS = 15 * 60
# One browser session gets five tries in the window. The deployment-wide cap is
# a backstop against a fresh session being used to go on guessing, not the
# mechanism that stops guessing: set equal to the session limit, as it once was,
# five wrong submissions from anybody closed the sign-in for the administrator
# too, and repeating that every fifteen minutes locked the only person who can
# moderate comments out of the portal for as long as they cared to keep it up.
#
# Fifty is far above any legitimate use and far below a feasible attack:
# guessing a password behind PBKDF2-HMAC-SHA256 at 600,000 rounds *and* a
# six-digit time-based code at fifty tries per quarter hour is not an attack
# anyone would mount. The work of slowing a single session down is done by the
# progressive delay below, which costs an attacker time without costing the
# administrator their account.
LOGIN_SESSION_LIMIT = 5
LOGIN_GLOBAL_LIMIT = 50
LOGIN_DELAY_CEILING_SECONDS = 4.0
MINIMUM_PBKDF2_ROUNDS = 600_000
MAXIMUM_PBKDF2_ROUNDS = 5_000_000
COMMENTS_SERVICE_ROLE_KEY = "CLONEONE_COMMENTS_SERVICE_ROLE_KEY"


def _setting(name: str) -> str:
    return str(os.getenv(name, "") or "").strip()


def _password_ok(password: str, encoded: str) -> bool:
    try:
        scheme, rounds_text, salt, expected = encoded.split("$", 3)
        rounds = int(rounds_text)
        if (
            scheme != "sha256"
            or not MINIMUM_PBKDF2_ROUNDS <= rounds <= MAXIMUM_PBKDF2_ROUNDS
            or len(salt) < 16
            or len(expected) != 64
            or any(character not in "0123456789abcdefABCDEF" for character in expected)
        ):
            return False
        actual = hashlib.pbkdf2_hmac(
            scheme,
            password.encode("utf-8"),
            salt.encode("utf-8"),
            rounds,
        ).hex()
        return hmac.compare_digest(actual, expected.casefold())
    except (TypeError, ValueError):
        return False


def _totp_ok(code: str, secret: str) -> bool:
    normalized_code = str(code or "").strip()
    normalized_secret = str(secret or "").upper().replace(" ", "")
    if len(normalized_code) != 6 or not normalized_code.isascii() or not normalized_code.isdigit():
        return False
    if len(normalized_secret) < 16:
        return False
    try:
        key = base64.b32decode(normalized_secret, casefold=True)
        current_counter = int(time.time() // 30)
        # The one-step tolerance either side is kept: hosted clocks drift, and
        # narrowing the window would cost a real administrator sign-ins without
        # costing an attacker anything once replay is refused below.
        for counter in (current_counter - 1, current_counter, current_counter + 1):
            digest = hmac.new(key, counter.to_bytes(8, "big"), hashlib.sha1).digest()
            offset = digest[-1] & 15
            token = (int.from_bytes(digest[offset : offset + 4], "big") & 0x7FFFFFFF) % 1_000_000
            if hmac.compare_digest(f"{token:06d}", normalized_code):
                # Correct, but a correct code is not necessarily an unused one:
                # within the tolerance window the same six digits stay valid for
                # up to ninety seconds. Spend each counter once.
                if not totp_counter_is_unused("administrator", counter):
                    security_event("admin_login", outcome="rejected", role="administrator")
                    return False
                return True
    except (ValueError, TypeError):
        pass
    return False


def _configured() -> bool:
    required = (
        "CLONEONE_ADMIN_EMAIL",
        "CLONEONE_ADMIN_PASSWORD_HASH",
        "CLONEONE_ADMIN_TOTP_SECRET",
    )
    return all(_setting(name) for name in required)


def _clear_authentication() -> None:
    for key in (AUTH_KEY, AUTH_STARTED_KEY, AUTH_ACTIVITY_KEY):
        st.session_state.pop(key, None)


def _authenticated_session_is_current(now: float) -> bool:
    if not st.session_state.get(AUTH_KEY):
        return False
    started = float(st.session_state.get(AUTH_STARTED_KEY, 0))
    activity = float(st.session_state.get(AUTH_ACTIVITY_KEY, 0))
    if now - activity > IDLE_TIMEOUT_SECONDS or now - started > ABSOLUTE_TIMEOUT_SECONDS:
        _clear_authentication()
        security_event("admin_session", outcome="expired", role="administrator")
        return False
    st.session_state[AUTH_ACTIVITY_KEY] = now
    return True


def _delay_after_failed_attempts(earlier_attempts: int) -> None:
    """Make each further try from this session slower.

    Doubling from a quarter of a second and capped, so five tries cost a few
    seconds in total. The point is to make a session the expensive thing to
    retry in, so the deployment-wide cap does not have to be set low enough to
    lock the administrator out. Separate from ``_login`` so that tests can
    replace it.
    """
    if earlier_attempts < 1:
        return
    time.sleep(min(0.25 * (2 ** (earlier_attempts - 1)), LOGIN_DELAY_CEILING_SECONDS))


def _login() -> bool:
    now = time.monotonic()
    if _authenticated_session_is_current(now):
        return True
    st.title("CloneOne Admin")
    if not _configured():
        st.error("Admin deployment is not configured. Add the required secrets before exposure.")
        return False
    with st.form("cloneone_admin_login_v2161"):
        email = st.text_input("Administrator email")
        password = st.text_input("Password", type="password")
        code = st.text_input("Authenticator code", max_chars=6)
        submitted = st.form_submit_button("Sign in")
    if submitted:
        # Counted before the limiter spends this attempt's slot, so the delay
        # reflects what has already been tried rather than including this try.
        earlier_attempts = session_rate_attempts(
            st.session_state, LOGIN_ACTION, window_seconds=LOGIN_WINDOW_SECONDS
        )
        try:
            enforce_session_rate_limit(
                st.session_state,
                LOGIN_ACTION,
                limit=LOGIN_SESSION_LIMIT,
                # Deployment-wide, because a fresh browser session must not be
                # a way to go on trying passwords -- but well above the session
                # limit, so that one visitor cannot close the sign-in for the
                # administrator. See the constants above.
                global_limit=LOGIN_GLOBAL_LIMIT,
                window_seconds=LOGIN_WINDOW_SECONDS,
            )
        except RateLimitExceeded as exc:
            security_event("admin_login", outcome="blocked", role="administrator")
            st.error(str(exc))
            return False
        _delay_after_failed_attempts(earlier_attempts)
        valid = (
            hmac.compare_digest(
                email.strip().casefold(),
                _setting("CLONEONE_ADMIN_EMAIL").casefold(),
            )
            and _password_ok(password, _setting("CLONEONE_ADMIN_PASSWORD_HASH"))
            and _totp_ok(code, _setting("CLONEONE_ADMIN_TOTP_SECRET"))
        )
        if valid:
            # The mistyped attempts that preceded a correct sign-in should not
            # go on counting against the administrator for the rest of the
            # window. The deployment-wide window keeps its entries.
            clear_session_rate_window(st.session_state, LOGIN_ACTION)
            st.session_state[AUTH_KEY] = True
            st.session_state[AUTH_STARTED_KEY] = now
            st.session_state[AUTH_ACTIVITY_KEY] = now
            security_event("admin_login", outcome="accepted", role="administrator")
            st.rerun()
        security_event("admin_login", outcome="rejected", role="administrator")
        st.error("Sign-in failed.")
    return False


def main() -> None:
    st.set_page_config(page_title="CloneOne Admin", page_icon="🛡️", layout="wide")
    if not _login():
        return
    st.title("CloneOne Admin")
    if st.button("Sign out"):
        _clear_authentication()
        security_event("admin_session", outcome="signed_out", role="administrator")
        st.rerun()
    st.caption("Private moderation dashboard. Never enter sequence data here.")
    st.subheader("Operations")
    readiness = deployment_readiness(role="admin")
    if readiness["ready"]:
        st.success("Configured deployment checks passed.")
    else:
        st.error("One or more required deployment checks failed.")
    st.dataframe(
        pd.DataFrame(readiness["checks"]),
        hide_index=True,
        width="stretch",
    )
    links = safe_dashboard_links()
    if links:
        columns = st.columns(min(3, len(links)))
        for index, (label, url) in enumerate(links):
            columns[index % len(columns)].link_button(label, url, width="stretch")
    else:
        st.info(
            "Configure reviewed HTTPS provider-dashboard links to open analytics, logs, "
            "uptime checks and security results from this private portal."
        )
    st.caption(
        "For tool popularity without visitor tracking, download Streamlit logs and run "
        "cloneone --summarize-security-log PATH. The summary contains aggregate buckets only."
    )

    st.subheader("Comments moderation")
    if not (_setting(COMMENTS_SERVICE_ROLE_KEY) or _setting("CLONEONE_COMMENTS_GITHUB_TOKEN")):
        st.info("Comments are optional and are not configured in this admin deployment.")
        return
    try:
        page = int(st.number_input("Comments page", min_value=1, step=1))
        comments = admin_comments(limit=50, offset=(page - 1) * 50)
        pending = pending_count()
    except CommentServiceError as exc:
        st.info(str(exc))
        return
    st.metric(
        "Comments awaiting review",
        pending,
    )
    if comments:
        frame = pd.DataFrame(comments).reindex(columns=["display_name", "institution", "parent_id", "status", "created_at", "body"])
        st.dataframe(frame, hide_index=True, width="stretch")
        options = {f"{row['display_name']} · {row['id']}": row for row in comments}
        chosen = st.selectbox("Moderate comment", list(options))
        row = options[chosen]
        st.caption("Deleted redacts the current name, institution, comment and reply. History and backups may retain copies. Use hidden for reversible removal.")
        statuses = ("pending", "approved", "hidden", "deleted")
        with st.form(f"moderate_{row['id']}"):
            status = st.selectbox("Status", statuses, index=statuses.index(row["status"]))
            reply = st.text_area(
                "CloneOne Team reply",
                value=row.get("admin_reply") or "",
                max_chars=1200,
            )
            save = st.form_submit_button("Save moderation decision")
        if save:
            try:
                moderate_comment(row["id"], status=status, admin_reply=reply)
            except (CommentServiceError, ValueError) as exc:
                st.error(str(exc))
            else:
                st.success("Saved.")
                st.rerun()


if __name__ == "__main__":
    main()
