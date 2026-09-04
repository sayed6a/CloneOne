"""Central production URLs and static web metadata for CloneOne deployments."""

from __future__ import annotations

import os
from urllib.parse import urlsplit, urlunsplit

from cloneone.public_tools import PublicTool, public_tools

DEFAULT_PUBLIC_SITE_BASE_URL = "https://cloneone.de"
DEFAULT_PUBLIC_APP_BASE_URL = "https://cloneone.streamlit.app"


def _https_base_url(value: str, *, default: str) -> str:
    candidate = str(value or default).strip().rstrip("/")
    parsed = urlsplit(candidate)
    if (
        parsed.scheme != "https"
        or not parsed.hostname
        or parsed.username
        or parsed.password
        or parsed.query
        or parsed.fragment
    ):
        raise ValueError("A credential-free HTTPS base URL is required.")
    return urlunsplit(("https", parsed.netloc, parsed.path.rstrip("/"), "", ""))


def public_site_base_url(environment: dict[str, str] | None = None) -> str:
    env = os.environ if environment is None else environment
    return _https_base_url(
        env.get("CLONEONE_PUBLIC_SITE_BASE_URL", ""),
        default=DEFAULT_PUBLIC_SITE_BASE_URL,
    )


def public_app_base_url(environment: dict[str, str] | None = None) -> str:
    env = os.environ if environment is None else environment
    value = env.get("CLONEONE_PUBLIC_APP_BASE_URL", "") or env.get(
        "CLONEONE_PUBLIC_APP_URL", ""
    )
    return _https_base_url(value, default=DEFAULT_PUBLIC_APP_BASE_URL)


def canonical_tool_url(tool: PublicTool, environment: dict[str, str] | None = None) -> str:
    return f"{public_site_base_url(environment)}/tools/{tool.slug}"


def application_tool_url(tool: PublicTool, environment: dict[str, str] | None = None) -> str:
    return f"{public_app_base_url(environment)}/{tool.slug}"


def software_application_json_ld(
    tool: PublicTool,
    environment: dict[str, str] | None = None,
) -> dict:
    """Return truthful schema.org data for cloneone.de's server-rendered page."""
    return {
        "@context": "https://schema.org",
        "@type": "SoftwareApplication",
        "name": tool.display_name,
        "applicationCategory": "ScienceApplication",
        "operatingSystem": "Web browser",
        "url": canonical_tool_url(tool, environment),
        "description": tool.meta_description,
        "isAccessibleForFree": True,
    }


def public_web_manifest(environment: dict[str, str] | None = None) -> tuple[dict, ...]:
    """Expose one deployment manifest without duplicating the route registry."""
    return tuple(
        {
            "id": tool.tool_id,
            "name": tool.display_name,
            "slug": tool.slug,
            "title": tool.page_title,
            "description": tool.meta_description,
            "canonical_url": canonical_tool_url(tool, environment),
            "application_url": application_tool_url(tool, environment),
            "json_ld": software_application_json_ld(tool, environment),
        }
        for tool in public_tools()
    )
