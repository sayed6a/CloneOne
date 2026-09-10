"""Streamlit upload controls with CloneOne's public-session limits."""

from __future__ import annotations

from typing import Any

from cloneone.ui.i18n import st

from cloneone.deployment import (
    MEBIBYTE,
    UPLOAD_EPOCH_KEY,
    register_uploads,
    unregister_upload_slot,
    upload_role_limit,
)


def limited_file_uploader(
    label: str,
    *,
    role: str,
    slot: str,
    key: str,
    accept_multiple_files: bool = False,
    **kwargs: Any,
) -> Any:
    """Render an uploader and reject data before any scientific parser runs."""
    epoch = int(st.session_state.get(UPLOAD_EPOCH_KEY, 0))
    widget_key = f"{key}_epoch_{epoch}"
    max_megabytes = upload_role_limit(role) // MEBIBYTE
    uploaded = st.file_uploader(
        label,
        key=widget_key,
        accept_multiple_files=accept_multiple_files,
        max_upload_size=max_megabytes,
        **kwargs,
    )
    if not uploaded:
        unregister_upload_slot(st.session_state, slot)
        return [] if accept_multiple_files else None
    try:
        register_uploads(st.session_state, slot=slot, uploaded=uploaded, role=role)
    except ValueError as exc:
        unregister_upload_slot(st.session_state, slot)
        st.error(str(exc))
        st.caption("Use Reset to remove the rejected selection from this browser session.")
        return [] if accept_multiple_files else None
    return uploaded

