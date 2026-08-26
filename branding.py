from __future__ import annotations

import base64
from functools import lru_cache
from importlib.resources import files

BRAND_BLUE = "#073B7C"
BRAND_CYAN = "#00A9A5"
BRAND_DARK = "#12355B"


@lru_cache(maxsize=1)
def _cloneone_logo_data_uri() -> str:
    """Return the packaged official CloneOne PNG as a browser-safe data URI."""
    payload=files("cloneone").joinpath("assets/cloneone_logo.png").read_bytes()
    encoded=base64.b64encode(payload).decode("ascii")
    return f"data:image/png;base64,{encoded}"


def cloneone_logo_svg(width=360, height=None):
    """Return responsive HTML for the official CloneOne logo.

    The historical function name is retained so existing workbench code and
    third-party imports do not need to change.
    """
    height_attr=f' height="{int(height)}"' if height is not None else ""
    return (
        '<div style="display:flex;align-items:center;margin:.15rem 0 .35rem 0;">'
        f'<img src="{_cloneone_logo_data_uri()}" width="{int(width)}"{height_attr} '
        'alt="CloneOne logo" style="max-width:100%;height:auto;object-fit:contain;"/>'
        '</div>'
    )


# >>> CloneOne official logo v2.13.2 >>>
def _cloneone_official_logo_data_uri_v2132() -> str:
    import base64
    from pathlib import Path

    logo_path = Path(__file__).resolve().parent / "cloneone" / "assets" / "cloneone_logo.png"
    if not logo_path.is_file():
        return ""
    payload = base64.b64encode(logo_path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{payload}"


def cloneone_logo_svg(width=360, height=None):
    """Return CloneOne's packaged official logo as inline HTML."""
    src = _cloneone_official_logo_data_uri_v2132()
    if not src:
        return '<div aria-label="CloneOne logo">CloneOne</div>'
    width = max(1, int(width))
    height_attr = "" if height is None else f' height="{max(1, int(height))}"'
    return (
        '<div style="margin:0 0 0.35rem 0;line-height:0">'
        f'<img src="{src}" alt="CloneOne logo" width="{width}"{height_attr} '
        'style="display:block;max-width:100%;height:auto;background:transparent;" />'
        '</div>'
    )
# <<< CloneOne official logo v2.13.2 <<<
