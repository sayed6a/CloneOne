"""Shared download-link configuration for Tutorial and About."""

from __future__ import annotations

import os
from dataclasses import dataclass
from urllib.parse import urlparse


@dataclass(frozen=True)
class DownloadTarget:
    identifier: str
    label: str
    environment_variable: str
    artifact: str


DOWNLOAD_TARGETS = (
    DownloadTarget("web", "Open CloneOne Web", "CLONEONE_WEB_URL", "Hosted web application"),
    DownloadTarget("windows", "Download for Windows", "CLONEONE_DOWNLOAD_WINDOWS_URL", ".exe installer"),
    DownloadTarget("mac-apple", "Download for macOS — Apple silicon", "CLONEONE_DOWNLOAD_MAC_APPLE_URL", ".dmg application"),
    DownloadTarget("mac-intel", "Download for macOS — Intel", "CLONEONE_DOWNLOAD_MAC_INTEL_URL", ".dmg application"),
    DownloadTarget("linux", "Download for Linux", "CLONEONE_DOWNLOAD_LINUX_URL", ".AppImage package"),
    DownloadTarget("source", "View source release", "CLONEONE_SOURCE_URL", "Source code"),
)


def configured_downloads() -> list[dict[str, str | bool]]:
    """Return safe HTTP(S) links; unconfigured targets remain visible but disabled."""
    rows = []
    for target in DOWNLOAD_TARGETS:
        candidate = os.getenv(target.environment_variable, "").strip()
        parsed = urlparse(candidate)
        available = parsed.scheme in {"http", "https"} and bool(parsed.netloc)
        rows.append(
            {
                "identifier": target.identifier,
                "label": target.label,
                "artifact": target.artifact,
                "url": candidate if available else "https://example.invalid/cloneone-coming-soon",
                "available": available,
            }
        )
    return rows
