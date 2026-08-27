"""Shared authentication presentation for CloneOne user-interface shells."""

from __future__ import annotations

import streamlit as st

from cloneone.auth import configured_auth_provider, development_auth_bypass


def auth_is_configured() -> bool:
    try:
        return bool(st.secrets.get("auth"))
    except Exception:  # noqa: BLE001 - Streamlit secrets backends expose provider-specific errors.
        return False


def is_authenticated() -> bool:
    if development_auth_bypass():
        return True
    try:
        return bool(st.user.is_logged_in)
    except Exception:  # noqa: BLE001 - Streamlit user proxies vary outside a configured app.
        return False


def current_user_label() -> str:
    if development_auth_bypass():
        return "Local development user"
    for key in ("name", "email"):
        try:
            value = st.user.get(key)
        except Exception:  # noqa: BLE001 - tolerate missing provider-specific claims.
            value = None
        if value:
            return str(value)
    return "Signed-in user"


def start_login() -> None:
    """Delegate login/account creation to the configured OIDC provider."""
    try:
        provider = configured_auth_provider()
        if provider:
            st.login(provider)
        else:
            st.login()
    except Exception as exc:  # noqa: BLE001 - display identity-provider startup errors safely.
        st.error(f"Secure sign-in could not be started: {exc}")


def render_access_gate(*, requested_workspace: str = "this workspace") -> None:
    """Protect project and tool surfaces while leaving showcase pages public."""
    _left, center, _right = st.columns([1.15, 2.7, 1.15])
    with center, st.container(border=True):
        st.markdown("## Continue to CloneOne")
        st.markdown("### Free use — login required")
        st.write(
            f"Sign in before opening {requested_workspace}, creating or selecting a project "
            "directory, or running a scientific tool."
        )
        if auth_is_configured():
            login_col, signup_col = st.columns(2)
            login_col.button(
                "Log in",
                type="primary",
                icon=":material/login:",
                use_container_width=True,
                on_click=start_login,
                key="cloneone_access_login_v2137",
            )
            signup_col.button(
                "Create account",
                icon=":material/person_add:",
                use_container_width=True,
                on_click=start_login,
                key="cloneone_access_signup_v2137",
                help="Account creation is handled securely by the configured identity provider.",
            )
        else:
            st.button(
                "Log in or create account",
                type="primary",
                icon=":material/login:",
                use_container_width=True,
                disabled=True,
                key="cloneone_access_unconfigured_v2137",
            )
            st.info(
                "Secure sign-in has not been connected in this installation. Configure an "
                "OpenID Connect provider before public use."
            )
        st.caption(
            "CloneOne does not store passwords. Authentication, password policy, verification "
            "and account recovery remain with the configured identity provider."
        )
