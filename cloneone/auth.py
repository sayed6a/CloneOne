"""Small, provider-neutral authentication configuration helpers."""

from __future__ import annotations

import os
from collections.abc import Mapping

AUTH_MODE_ENV = "CLONEONE_AUTH_MODE"
AUTH_PROVIDER_ENV = "CLONEONE_AUTH_PROVIDER"


def auth_mode(environment: Mapping[str, str] | None = None) -> str:
    """Return the configured authentication mode.

    Authentication is required by default. The development mode is an explicit
    local/test bypass and must never be enabled in a public deployment.
    """
    env = os.environ if environment is None else environment
    value = str(env.get(AUTH_MODE_ENV, "required") or "required").strip().lower()
    return "development" if value == "development" else "required"


def development_auth_bypass(environment: Mapping[str, str] | None = None) -> bool:
    return auth_mode(environment) == "development"


def configured_auth_provider(environment: Mapping[str, str] | None = None) -> str | None:
    """Return an optional named OIDC provider for ``st.login``."""
    env = os.environ if environment is None else environment
    provider = str(env.get(AUTH_PROVIDER_ENV, "") or "").strip()
    return provider or None
