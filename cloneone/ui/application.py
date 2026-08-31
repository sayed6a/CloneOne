"""CloneOne public showcase and unified Tools application router."""

from __future__ import annotations

import runpy
from pathlib import Path

import streamlit as st

from cloneone import __version__
from cloneone.security import record_application_session
from cloneone.ui.basic_tools import render_basic_tools_workspace
from cloneone.ui.showcase import render_showcase

st.set_page_config(
    page_title=f"CloneOne {__version__}",
    page_icon="🧬",
    layout="wide",
)
record_application_session(st.session_state)


surface = st.session_state.get("cloneone_surface_v2137", "showcase")
if surface in {"basic", "cloning"}:
    # Compatibility for links/session state created by CloneOne 2.14.x.
    st.session_state["cloneone_tools_workspace_v2150"] = surface
    surface = "tools"
    st.session_state["cloneone_surface_v2137"] = surface
if surface not in {"showcase", "tools"}:
    surface = "showcase"
    st.session_state["cloneone_surface_v2137"] = surface

if surface == "showcase":
    render_showcase()
else:
    workspace = st.session_state.get("cloneone_tools_workspace_v2150", "basic")
    if workspace == "cloning":
        workbench = Path(__file__).resolve().with_name("workbench.py")
        runpy.run_path(
            str(workbench),
            init_globals={"CLONEONE_EMBEDDED_SHELL": True},
            run_name="__main__",
        )
    else:
        st.session_state["cloneone_tools_workspace_v2150"] = "basic"
        render_basic_tools_workspace()
