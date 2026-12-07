"""Download links and the shared trial code shown on the public Home page.

The repository is private, so the installers are hosted somewhere public and
each link is set in the deployment's settings (Streamlit secrets or the
environment), never in the code:

    CLONEONE_DOWNLOAD_MAC_APPLE_URL    macOS app for Apple silicon (.zip)
    CLONEONE_DOWNLOAD_WINDOWS_URL      Windows installer (.exe)
    CLONEONE_DOWNLOAD_WINDOWS_ZIP_URL  Windows portable copy (.zip)
    CLONEONE_TRIAL_CODE                the short code everyone may type

A link that is missing or not http(s) leaves its download shown as not yet
available. The trial code is shown only while the desktop app can still
activate it: it must be one of the codes in cloneone/data/trial_codes.json,
its signed key must verify against the app's public key, and its activate-by
day must not have passed.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from datetime import UTC, date, datetime
from urllib.parse import urlparse

from cloneone.licensing.keys import (
    KeyRejected,
    code_hash,
    load_codes,
    load_public_key,
    normalize_code,
    read_key,
)

TRIAL_CODE_VARIABLE = "CLONEONE_TRIAL_CODE"


@dataclass(frozen=True)
class DownloadTarget:
    identifier: str
    label: str
    environment_variable: str
    artifact: str


DOWNLOAD_TARGETS = (
    DownloadTarget(
        "mac", "Download for macOS", "CLONEONE_DOWNLOAD_MAC_APPLE_URL", "Apple silicon app (.zip)"
    ),
    DownloadTarget(
        "windows", "Download the Windows installer", "CLONEONE_DOWNLOAD_WINDOWS_URL", "Installer (.exe)"
    ),
    DownloadTarget(
        "windows-portable",
        "Download the portable Windows copy",
        "CLONEONE_DOWNLOAD_WINDOWS_ZIP_URL",
        "Portable copy (.zip)",
    ),
)


def configured_downloads() -> dict[str, dict[str, str | bool]]:
    """Every download by identifier; only safe http(s) links are available."""
    rows = {}
    for target in DOWNLOAD_TARGETS:
        candidate = os.getenv(target.environment_variable, "").strip()
        parsed = urlparse(candidate)
        available = parsed.scheme in {"http", "https"} and bool(parsed.netloc)
        rows[target.identifier] = {
            "label": target.label,
            "artifact": target.artifact,
            "url": candidate if available else "",
            "available": available,
        }
    return rows


@dataclass(frozen=True)
class SharedTrialCode:
    code: str  # grouped for reading, e.g. ABCD-EFGH-JKLM-NPQR
    activate_by: date
    days: int


def _grouped(code: str) -> str:
    return "-".join(code[index : index + 4] for index in range(0, len(code), 4))


def shared_trial_code(today: date | None = None) -> SharedTrialCode | None:
    """The configured trial code, or None unless the desktop app would accept it today."""
    code = normalize_code(os.getenv(TRIAL_CODE_VARIABLE, ""))
    if code is None:
        return None
    signed_key = load_codes().get(code_hash(code))
    public_key = load_public_key()
    if signed_key is None or public_key is None:
        return None
    try:
        _, terms = read_key(signed_key, public_key)
    except KeyRejected:
        return None
    if (today or datetime.now(UTC).date()) > terms.activate_by:
        return None
    return SharedTrialCode(_grouped(code), terms.activate_by, terms.days)
