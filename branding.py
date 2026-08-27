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
        '<div style="display:flex;align-items:center;margin:.45rem 0 .40rem 0;line-height:0">'
        f'<img src="{_cloneone_logo_data_uri()}" width="{max(1, int(width))}"{height_attr} '
        'alt="CloneOne logo" style="display:block;max-width:100%;height:auto;object-fit:contain;'
        'background:transparent;"/>'
        '</div>'
    )
