"""Safe export helpers used by CloneOne UI download buttons."""

from __future__ import annotations

import re
from typing import Any


def safe_export_stem(value: str | None, *, fallback: str = "download") -> str:
    """Normalize a user-facing export stem into a safe filesystem filename prefix."""
    candidate = str(value or "").strip()
    candidate = candidate.replace("\\", "/")
    candidate = candidate.split("/")[-1]
    candidate = re.sub(r"[^A-Za-z0-9._ -]+", "-", candidate)
    candidate = re.sub(r"[\s_]+", "-", candidate)
    candidate = candidate.strip("._ -")
    candidate = re.sub(r"-+", "-", candidate)
    return candidate or fallback


def safe_export_filename(value: str | None, *, fallback: str = "download") -> str:
    """Return a safe export filename including the given extension if present."""
    candidate = str(value or "").strip()
    if not candidate:
        return fallback
    name = safe_export_stem(candidate, fallback=fallback)
    if "." in candidate:
        suffix = candidate.rsplit(".", 1)[1]
        if suffix and re.fullmatch(r"[A-Za-z0-9]+", suffix):
            return f"{name}.{suffix}"
    return name


def branded_download_button(
    container: Any,
    label: str,
    data: Any,
    file_name: str,
    mime: str = "application/octet-stream",
    *,
    tool: str = "CloneOne",
    **kwargs: Any,
) -> Any:
    """Render a CloneOne-branded download button without leaking unsafe export names."""
    file_name = safe_export_filename(file_name, fallback="download")
    if not hasattr(container, "download_button"):
        raise TypeError("A Streamlit container or st object is required for branded_download_button().")
    download_kwargs: dict[str, Any] = dict(kwargs)
    download_kwargs.setdefault("mime", mime)
    download_kwargs.setdefault("key", f"download_{tool.lower().replace(' ', '_')}_{file_name}")
    if "help" not in download_kwargs:
        download_kwargs["help"] = f"Export from {tool}"
    return container.download_button(label, data=data, file_name=file_name, **download_kwargs)


__all__ = ["branded_download_button", "safe_export_filename", "safe_export_stem"]
