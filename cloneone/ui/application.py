"""CloneOne Stage 2 application router."""

from __future__ import annotations

import runpy
from pathlib import Path

import streamlit as st

from branding import cloneone_logo_svg
from cloneone import __version__
from cloneone.ui.auth_ui import is_authenticated, render_access_gate
from cloneone.ui.basic_tools import render_basic_tools_workspace
from cloneone.ui.showcase import render_showcase

st.set_page_config(
    page_title=f"CloneOne {__version__}",
    page_icon="🧬",
    layout="wide",
)


def _return_to_showcase() -> None:
    st.session_state["cloneone_surface_v2137"] = "showcase"
    st.session_state["showcase_top_nav_v2137"] = "Tools"


surface = st.session_state.get("cloneone_surface_v2137", "showcase")
if surface not in {"showcase", "basic", "cloning"}:
    surface = "showcase"
    st.session_state["cloneone_surface_v2137"] = surface

if surface == "showcase":
    render_showcase()
elif not is_authenticated():
    st.markdown(cloneone_logo_svg(width=205), unsafe_allow_html=True)
    st.button(
        "Back to showcase",
        icon=":material/arrow_back:",
        key="access_gate_back_v2137",
        on_click=_return_to_showcase,
    )
    requested = "the Basic Tools workspace" if surface == "basic" else "the Cloning Tools workspace"
    render_access_gate(requested_workspace=requested)
elif surface == "basic":
    render_basic_tools_workspace()
else:
    workbench = Path(__file__).resolve().with_name("workbench.py")
    runpy.run_path(
        str(workbench),
        init_globals={"CLONEONE_EMBEDDED_SHELL": True},
        run_name="__main__",
    )
