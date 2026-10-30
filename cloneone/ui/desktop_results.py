"""CloneOne for Mac: a tool's download buttons become "Save … to library".

Pressing one keeps the file as a pending library result, with the tool and
the library items it used, until the Mac window's Save sheet stores it.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import streamlit as _st

from cloneone.desktop.tool_catalog import entry_for_route
from cloneone.desktop_bridge import current_route, inputs_for, write_pending_result

_BUTTON_OPTIONS = (
    "key",
    "help",
    "on_click",
    "args",
    "kwargs",
    "type",
    "icon",
    "disabled",
    "width",
    "use_container_width",
)


def save_label(label: str) -> str:
    """'Download GenBank' -> 'Save GenBank to library'."""
    text = str(label or "").strip()
    if text.lower().startswith("download "):
        text = text[len("download ") :]
    return f"Save {text} to library" if text else "Save to library"


def _payload(data) -> bytes:
    if callable(data):
        data = data()
    if isinstance(data, str):
        return data.encode("utf-8")
    if isinstance(data, (bytes, bytearray, memoryview)):
        return bytes(data)
    if hasattr(data, "getvalue"):
        return bytes(data.getvalue())
    if hasattr(data, "read"):
        return bytes(data.read())
    raise TypeError("CloneOne cannot save this kind of result to the library.")


def _tool_title(route: str) -> str:
    try:
        return entry_for_route(route).label
    except KeyError:
        from cloneone.public_tools import public_tools

        for tool in public_tools():
            if tool.slug == route:
                return tool.display_name
        return route


def save_to_library_button(container, args: Sequence, kwargs: Mapping) -> bool:
    """Draw the replacement button on ``container`` with the download button's arguments."""
    args = list(args)
    label = args[0] if args else kwargs.get("label", "Download")
    data = args[1] if len(args) > 1 else kwargs.get("data")
    file_name = (args[2] if len(args) > 2 else kwargs.get("file_name")) or "result"
    mime = (args[3] if len(args) > 3 else kwargs.get("mime")) or "application/octet-stream"
    options = {name: kwargs[name] for name in _BUTTON_OPTIONS if name in kwargs}
    clicked = container.button(save_label(label), **options)
    if clicked:
        state = _st.session_state
        route = current_route(state)
        write_pending_result(
            data=_payload(data),
            file_name=str(file_name),
            mime=str(mime),
            tool_route=route,
            tool_title=_tool_title(route),
            input_ids=inputs_for(state),
        )
        _st.toast("Saved to Unsaved results. Choose where to keep it in the CloneOne window.")
    return clicked
