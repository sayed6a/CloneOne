"""CloneOne Stage 2 application router."""

from __future__ import annotations

import runpy
from pathlib import Path

import streamlit as st

from cloneone import __version__
from cloneone.deployment import clear_all_session_data
from cloneone.ui.basic_tools import render_basic_tools_workspace
from cloneone.ui.showcase import render_showcase

st.set_page_config(
    page_title=f"CloneOne {__version__}",
    page_icon="🧬",
    layout="wide",
)


def _return_to_showcase() -> None:
    clear_all_session_data(st.session_state, preserve_navigation=False)
    st.session_state["cloneone_surface_v2137"] = "showcase"
    st.session_state["showcase_top_nav_v2137"] = "Tools"


surface = st.session_state.get("cloneone_surface_v2137", "showcase")
if surface not in {"showcase", "basic", "cloning"}:
    surface = "showcase"
    st.session_state["cloneone_surface_v2137"] = surface

if surface == "showcase":
    render_showcase()
elif surface == "basic":
    render_basic_tools_workspace()
else:
    workbench = Path(__file__).resolve().with_name("workbench.py")
    runpy.run_path(
        str(workbench),
        init_globals={"CLONEONE_EMBEDDED_SHELL": True},
        run_name="__main__",
    )
