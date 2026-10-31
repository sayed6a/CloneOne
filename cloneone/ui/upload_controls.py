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
from cloneone.desktop_bridge import desktop_mode


def library_picker_label(label: str) -> str:
    """'Upload a sequence file' -> 'Choose a sequence file from library'."""
    text = str(label or "").strip()
    if text.lower().startswith("upload "):
        return f"Choose {text[len('upload '):]} from library"
    return f"{text} (from library)"


HANDED_PICKER_KEY = "desktop_handed_item_picker"


def _handed_item(widget_key: str, offered: Any) -> str | None:
    """The item the tool was opened with, preselected once per page: in the first
    picker that takes its file type, so one item never fills two different inputs."""
    handed = st.query_params.get("item")
    if not handed or handed not in offered:
        return None
    claimed = st.session_state.get(HANDED_PICKER_KEY)
    if claimed is None:
        claimed = st.session_state[HANDED_PICKER_KEY] = (handed, widget_key)
    return handed if tuple(claimed) == (handed, widget_key) else None


def _library_picker(
    label: str,
    *,
    role: str,
    widget_key: str,
    accept_multiple_files: bool,
    types: Any,
    input_slot: str | None,
) -> Any:
    """CloneOne for Mac: choose library items instead of uploading files. Returns the
    same upload-like objects, so every tool reads them exactly as uploads. The chosen
    items are recorded as the tool's inputs under ``input_slot`` (None: not recorded)."""
    from cloneone.desktop_bridge import note_inputs, open_library_item, picker_items

    empty = [] if accept_multiple_files else None
    labels = {item.item_id: item.label for item in picker_items(types)}
    if not labels:
        st.info("No matching files in your CloneOne library yet. Add them with Import.")
        return empty
    handed = _handed_item(widget_key, labels)
    if accept_multiple_files:
        chosen = st.multiselect(
            library_picker_label(label),
            list(labels),
            default=[handed] if handed else None,
            format_func=labels.get,
            key=widget_key,
        )
    else:
        options = [None, *labels]
        choice = st.selectbox(
            library_picker_label(label),
            options,
            index=options.index(handed) if handed else 0,
            format_func=lambda item_id: "Choose an item…" if item_id is None else labels[item_id],
            key=widget_key,
        )
        chosen = [choice] if choice else []
    limit = upload_role_limit(role)
    files = []
    for item_id in chosen:
        try:
            upload = open_library_item(item_id)
        except (FileNotFoundError, PermissionError) as exc:
            st.error(str(exc))
            return empty
        size = len(upload.getvalue())
        if size > limit:
            st.error(
                f"{upload.name} is {size / MEBIBYTE:.1f} MB; this input is limited to "
                f"{limit // MEBIBYTE} MB."
            )
            return empty
        upload.library_item_id = item_id
        files.append(upload)
    if input_slot is not None:
        note_inputs(st.session_state, chosen, slot=input_slot)
    if accept_multiple_files:
        return files
    return files[0] if files else None


def limited_file_uploader(
    label: str,
    *,
    role: str,
    slot: str,
    key: str,
    accept_multiple_files: bool = False,
    record_inputs: bool = True,
    **kwargs: Any,
) -> Any:
    """Render an uploader and reject data before any scientific parser runs.

    ``record_inputs`` (CloneOne for Mac only): picked items count as the tool's
    inputs at once; a caller that loads them in a later step records them itself.
    """
    epoch = int(st.session_state.get(UPLOAD_EPOCH_KEY, 0))
    widget_key = f"{key}_epoch_{epoch}"
    if desktop_mode():
        return _library_picker(
            label,
            role=role,
            widget_key=widget_key,
            accept_multiple_files=accept_multiple_files,
            types=kwargs.get("type"),
            input_slot=slot if record_inputs else None,
        )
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

