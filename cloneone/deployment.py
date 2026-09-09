"""Public-deployment limits and session-data lifecycle helpers.

CloneOne's public Streamlit release keeps user inputs in the current Streamlit
session only.  This module intentionally contains no filesystem persistence,
database connection, account identifier, or user-data logging.
"""

from __future__ import annotations

from collections.abc import Iterable, MutableMapping
from dataclasses import dataclass
from typing import Any

from cloneone.security import RATE_STATE_KEY, SESSION_EVENT_KEY, security_event

MEBIBYTE = 1024 * 1024

PLASMID_FILE_LIMIT_BYTES = 1 * MEBIBYTE
INSERT_FILE_LIMIT_BYTES = 1 * MEBIBYTE
GENOME_FILE_LIMIT_BYTES = 25 * MEBIBYTE
SESSION_FILE_LIMIT_BYTES = 30 * MEBIBYTE
MAX_UPLOAD_FILES_PER_SLOT = 100
MAX_UPLOAD_FILES_PER_SESSION = 250
MAX_UPLOAD_FILENAME_CHARACTERS = 255

UPLOAD_REGISTRY_KEY = "cloneone_public_upload_registry_v2140"
UPLOAD_EPOCH_KEY = "cloneone_public_upload_epoch_v2140"
UPLOAD_RESET_MODE_KEY = "cloneone_public_upload_reset_mode_v2182"

UPLOAD_ROLES = {
    "plasmid": ("Plasmid / vector", PLASMID_FILE_LIMIT_BYTES),
    "insert": ("Gene of interest / insert", INSERT_FILE_LIMIT_BYTES),
    "genome": ("Genome", GENOME_FILE_LIMIT_BYTES),
}

NAVIGATION_STATE_KEYS = frozenset(
    {
        "cloneone_surface_v2137",
        "showcase_top_nav_v2137",
        "showcase_home_section_v2137",
        "showcase_resources_section_v2137",
        "showcase_download_section_v2137",
        "showcase_install_platform_v2137",
        "showcase_support_section_v2137",
        "showcase_legal_section_v2140",
        "showcase_home_page_v2160",
        "cloneone_tools_workspace_v2150",
        "basic_tools_domain_v2190",
        "basic_tools_active_v2137",
        "workflow_tabs",
    }
)
SYSTEM_STATE_KEYS = frozenset({RATE_STATE_KEY, SESSION_EVENT_KEY})
DISPLAY_PREFERENCE_KEYS = frozenset({'cloneone_language','cloneone_theme'})


@dataclass(frozen=True)
class UploadSummary:
    """Validated metadata retained without retaining file contents."""

    name: str
    size: int
    role: str


def upload_role_limit(role: str) -> int:
    """Return the per-file byte limit for an approved upload role."""
    normalized = str(role or "").strip().lower()
    if normalized not in UPLOAD_ROLES:
        raise ValueError(f"Unknown upload category: {role}")
    return UPLOAD_ROLES[normalized][1]


def _as_files(uploaded: Any) -> list[Any]:
    if uploaded is None:
        return []
    if isinstance(uploaded, (list, tuple)):
        return [item for item in uploaded if item is not None]
    return [uploaded]


def _file_size(uploaded: Any) -> int:
    size = getattr(uploaded, "size", None)
    if size is not None:
        return int(size)
    if hasattr(uploaded, "getvalue"):
        return len(uploaded.getvalue())
    raise ValueError("The uploaded file size could not be determined safely.")


def validate_uploads(
    uploaded: Any,
    *,
    role: str,
    existing_session_bytes: int = 0,
) -> tuple[UploadSummary, ...]:
    """Validate per-file and total-session limits before parsing file content."""
    normalized = str(role or "").strip().lower()
    limit = upload_role_limit(normalized)
    label = UPLOAD_ROLES[normalized][0]
    summaries: list[UploadSummary] = []
    selected = _as_files(uploaded)
    if len(selected) > MAX_UPLOAD_FILES_PER_SLOT:
        security_event("upload_validation", outcome="rejected_file_count", role=normalized)
        raise ValueError(
            f"One upload control accepts at most {MAX_UPLOAD_FILES_PER_SLOT} files at a time."
        )
    for item in selected:
        size = _file_size(item)
        name = str(getattr(item, "name", "uploaded_file") or "uploaded_file")
        if len(name) > MAX_UPLOAD_FILENAME_CHARACTERS or any(
            ord(character) < 32 for character in name
        ):
            security_event(
                "upload_validation", outcome="rejected_filename", role=normalized, size=size
            )
            raise ValueError("An uploaded filename is invalid or too long.")
        if size > limit:
            security_event(
                "upload_validation", outcome="rejected_file_size", role=normalized, size=size
            )
            raise ValueError(
                f"{label} files are limited to {limit // MEBIBYTE} MB. "
                f"'{name}' is {size / MEBIBYTE:.2f} MB."
            )
        summaries.append(UploadSummary(name=name, size=size, role=normalized))
    prospective_total = int(existing_session_bytes) + sum(item.size for item in summaries)
    if prospective_total > SESSION_FILE_LIMIT_BYTES:
        security_event(
            "upload_validation",
            outcome="rejected_session_size",
            role=normalized,
            size=prospective_total,
        )
        raise ValueError(
            "Uploaded files are limited to 30 MB in total for one browser session. "
            f"The current selection would use {prospective_total / MEBIBYTE:.2f} MB."
        )
    return tuple(summaries)


def register_uploads(
    state: MutableMapping[str, Any],
    *,
    slot: str,
    uploaded: Any,
    role: str,
) -> tuple[UploadSummary, ...]:
    """Register only upload metadata so the 30 MB session limit is enforceable."""
    registry = dict(state.get(UPLOAD_REGISTRY_KEY, {}))
    registry.pop(slot, None)
    existing = sum(int(item.get("size", 0)) for values in registry.values() for item in values)
    summaries = validate_uploads(uploaded, role=role, existing_session_bytes=existing)
    existing_count = sum(len(values) for values in registry.values())
    if existing_count + len(summaries) > MAX_UPLOAD_FILES_PER_SESSION:
        security_event("upload_validation", outcome="rejected_session_count", role=role)
        raise ValueError(
            f"Uploaded files are limited to {MAX_UPLOAD_FILES_PER_SESSION} in one browser session."
        )
    if summaries:
        registry[slot] = [
            {"name": item.name, "size": item.size, "role": item.role} for item in summaries
        ]
    state[UPLOAD_REGISTRY_KEY] = registry
    security_event(
        "upload_validation",
        outcome="accepted",
        role=role,
        size=sum(item.size for item in summaries),
    )
    return summaries


def unregister_upload_slot(state: MutableMapping[str, Any], slot: str) -> None:
    registry = dict(state.get(UPLOAD_REGISTRY_KEY, {}))
    registry.pop(slot, None)
    if registry:
        state[UPLOAD_REGISTRY_KEY] = registry
    else:
        state.pop(UPLOAD_REGISTRY_KEY, None)


def session_upload_bytes(state: MutableMapping[str, Any]) -> int:
    registry = state.get(UPLOAD_REGISTRY_KEY, {})
    return sum(int(item.get("size", 0)) for values in registry.values() for item in values)


def _next_upload_epoch(state: MutableMapping[str, Any]) -> int:
    epoch = int(state.get(UPLOAD_EPOCH_KEY, 0)) + 1
    state[UPLOAD_EPOCH_KEY] = epoch
    return epoch


def clear_keys(
    state: MutableMapping[str, Any],
    *,
    prefixes: Iterable[str] = (),
    exact: Iterable[str] = (),
) -> None:
    """Remove selected session values and rotate upload-widget identity."""
    prefix_values = tuple(str(value) for value in prefixes)
    exact_values = frozenset(str(value) for value in exact)
    for key in list(state.keys()):
        key_text = str(key)
        if key_text in exact_values or any(key_text.startswith(prefix) for prefix in prefix_values):
            state.pop(key, None)
    state.pop(UPLOAD_REGISTRY_KEY, None)
    _next_upload_epoch(state)


def clear_all_session_data(
    state: MutableMapping[str, Any],
    *,
    preserve_navigation: bool = True,
    show_empty_uploader: bool = False,
) -> None:
    """Remove all user-derived data while optionally retaining the current page."""
    # The selected input mode is a UI preference, not biological user data.
    # Preserve it so a reset does not render a paste form as an uploader (or
    # vice versa) on the next Streamlit rerun.
    preserved_source_methods = {
        str(key): value
        for key, value in state.items()
        if str(key).endswith("_source_method")
        and value in {"Paste sequence", "Upload file"}
    }
    preserved = {
        key: state[key] for key in NAVIGATION_STATE_KEYS if preserve_navigation and key in state
    }
    preserved.update({key: state[key] for key in SYSTEM_STATE_KEYS if key in state})
    preserved.update({key: state[key] for key in DISPLAY_PREFERENCE_KEYS if key in state})
    preserved.update(preserved_source_methods)
    next_epoch = int(state.get(UPLOAD_EPOCH_KEY, 0)) + 1
    for key in list(state.keys()):
        state.pop(key, None)
    state.update(preserved)
    state[UPLOAD_EPOCH_KEY] = next_epoch
    if show_empty_uploader:
        # The shared input layer consumes this one-shot hint to ensure its
        # uploader widget gets a new identity. It must not override the source
        # mode preserved above.
        state[UPLOAD_RESET_MODE_KEY] = True
