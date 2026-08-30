"""Deploy separately from the public CloneOne app (for example, admin.cloneone.de)."""

from __future__ import annotations

import base64
import hashlib
import hmac
import os
import time

import pandas as pd
import streamlit as st

from cloneone.support_comments import CommentServiceError, admin_comments, moderate_comment


def _setting(name: str) -> str:
    return str(os.getenv(name, "") or "").strip()


def _password_ok(password: str, encoded: str) -> bool:
    try:
        scheme, rounds, salt, expected = encoded.split("$", 3)
        actual = hashlib.pbkdf2_hmac(scheme, password.encode(), salt.encode(), int(rounds)).hex()
        return hmac.compare_digest(actual, expected)
    except (TypeError, ValueError):
        return False


def _totp_ok(code: str, secret: str) -> bool:
    try:
        key = base64.b32decode(secret.upper().replace(" ", ""), casefold=True)
        for counter in (int(time.time() // 30) - 1, int(time.time() // 30), int(time.time() // 30) + 1):
            digest = hmac.new(key, counter.to_bytes(8, "big"), hashlib.sha1).digest()
            offset = digest[-1] & 15
            token = (int.from_bytes(digest[offset:offset + 4], "big") & 0x7fffffff) % 1_000_000
            if hmac.compare_digest(f"{token:06d}", str(code).strip()):
                return True
    except (ValueError, TypeError):
        pass
    return False


def _configured() -> bool:
    return bool(_setting("CLONEONE_ADMIN_EMAIL") and _setting("CLONEONE_ADMIN_PASSWORD_HASH") and _setting("CLONEONE_ADMIN_TOTP_SECRET") and _setting("CLONEONE_COMMENTS_SERVICE_ROLE_KEY"))


def _login() -> bool:
    if st.session_state.get("cloneone_admin_authenticated_v2161"):
        return True
    st.title("CloneOne Admin")
    if not _configured():
        st.error("Admin deployment is not configured. Add the required secrets before exposing this app.")
        return False
    with st.form("cloneone_admin_login_v2161"):
        email = st.text_input("Administrator email")
        password = st.text_input("Password", type="password")
        code = st.text_input("Authenticator code", max_chars=6)
        submitted = st.form_submit_button("Sign in")
    if submitted:
        valid = hmac.compare_digest(email.strip().casefold(), _setting("CLONEONE_ADMIN_EMAIL").casefold()) and _password_ok(password, _setting("CLONEONE_ADMIN_PASSWORD_HASH")) and _totp_ok(code, _setting("CLONEONE_ADMIN_TOTP_SECRET"))
        if valid:
            st.session_state["cloneone_admin_authenticated_v2161"] = True
            st.rerun()
        st.error("Sign-in failed.")
    return False


def main() -> None:
    st.set_page_config(page_title="CloneOne Admin", page_icon="🛡️", layout="wide")
    if not _login():
        return
    st.title("CloneOne Admin")
    if st.button("Sign out"):
        st.session_state.pop("cloneone_admin_authenticated_v2161", None)
        st.rerun()
    st.caption("Private moderation and operational dashboard. Never enter sequence data here.")
    analytics_url = _setting("CLONEONE_ANALYTICS_DASHBOARD_URL")
    if analytics_url.startswith("https://"):
        st.link_button("Open aggregate traffic dashboard", analytics_url)
    else:
        st.info("Connect a privacy-preserving aggregate analytics dashboard to enable traffic trends. Raw IP addresses and sequence data must not be collected.")
    try:
        comments = admin_comments()
    except CommentServiceError as exc:
        st.error(str(exc))
        return
    st.metric("Comments awaiting review", sum(row.get("status") == "pending" for row in comments))
    if comments:
        st.dataframe(pd.DataFrame(comments)[["display_name", "status", "created_at", "body"]], hide_index=True, width="stretch")
        options = {f"{row['display_name']} · {row['id']}": row for row in comments}
        chosen = st.selectbox("Moderate comment", list(options))
        row = options[chosen]
        with st.form("cloneone_moderate_comment_v2161"):
            status = st.selectbox("Status", ("pending", "approved", "hidden", "deleted"), index=("pending", "approved", "hidden", "deleted").index(row["status"]))
            reply = st.text_area("CloneOne Team reply", value=row.get("admin_reply") or "", max_chars=1200)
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
