"""CloneOne public showcase, Tools workspace and stable direct-route router."""

from __future__ import annotations

import runpy
import sys
from functools import partial
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))
for index, entry in enumerate(list(sys.path)):
    if entry and Path(entry).resolve() == PROJECT_ROOT.parent.resolve() and entry != str(PROJECT_ROOT):
        sys.path.pop(index)
        break
sys.path.insert(0, str(PROJECT_ROOT))

from cloneone import __version__
from cloneone.desktop_bridge import desktop_mode
from cloneone.operations import public_process_is_safe_to_serve
from cloneone.public_tools import public_tools
from cloneone.security import record_application_session, security_event
from cloneone.ui.basic_tools import render_basic_tools_workspace
from cloneone.ui.direct_tool_page import render_direct_tool_page
from cloneone.ui.i18n import st
from cloneone.ui.navigation_state import render_scroll_reset
from cloneone.ui.preferences import render_common_style, render_language_selector
from cloneone.ui.showcase import render_showcase

st.set_page_config(
    page_title=f"CloneOne {__version__}",
    page_icon="🧬",
    layout="wide",
)
if desktop_mode():
    # CloneOne for Mac shows one tool page at a time inside its own window.
    from cloneone.ui.desktop_pages import run_desktop_app

    run_desktop_app()
    st.stop()

# Refuse to serve a public process that can read administrator or service-role
# secrets, before any session is recorded or any page is rendered.
#
# deployment_readiness() reports the same condition, but it is only called by
# the administrator portal and the CLI -- so on its own it catches this once
# somebody opens a dashboard and reads a table. This check is the enforcing
# half: a misconfigured public deployment stops rather than serving while the
# report sits unread. The desktop build has already stopped above, and a
# process that declares itself local or admin is expected to hold these values,
# so neither reaches here. See cloneone/operations.py.
# The names of the offending variables are deliberately not rendered: this
# page is public, and naming which administrator secret is present tells an
# unauthenticated visitor more than it tells the operator, who has
# --deployment-check for exactly that.
_safe_to_serve, _ = public_process_is_safe_to_serve()
if not _safe_to_serve:
    security_event("application_session", outcome="blocked", role="public")
    st.error(
        "CloneOne is not configured correctly for public access and has stopped "
        "rather than serve. An administrator should review the deployment's "
        "secrets; `python -m cloneone --deployment-check` names the problem."
    )
    st.stop()

record_application_session(st.session_state)


def _render_home_route() -> None:
    """Preserve the established showcase and session-state Tools workflow."""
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


def _render_basic_tools_route() -> None:
    """Expose the complete Basic Tools workspace as a stable direct route."""
    st.session_state["cloneone_surface_v2137"] = "tools"
    st.session_state["cloneone_tools_workspace_v2150"] = "basic"
    render_basic_tools_workspace()


_NAVIGATION_PAGES: dict[str, object] = {}


def _render_direct_route(slug: str) -> None:
    render_direct_tool_page(slug, _NAVIGATION_PAGES)


home_page = st.Page(
    _render_home_route,
    title=f"CloneOne {__version__}",
    icon="🧬",
    default=True,
)
basic_tools_page = st.Page(
    _render_basic_tools_route,
    title=f"All Basic Tools | CloneOne",
    icon="🧰",
    url_path="basic-tools",
)
tool_pages = [
    st.Page(
        partial(_render_direct_route, tool.slug),
        title=tool.page_title,
        icon="🧬",
        url_path=tool.slug,
    )
    for tool in public_tools()
]
_NAVIGATION_PAGES["home"] = home_page
_NAVIGATION_PAGES["basic-tools"] = basic_tools_page
_NAVIGATION_PAGES.update(
    {tool.slug: page for tool, page in zip(public_tools(), tool_pages, strict=True)}
)

# CloneOne retains its intentional custom Home/Tools UI. Position="hidden"
# registers stable URLs without adding a second automatic navigation surface.
selected_page = st.navigation(
    [home_page, basic_tools_page, *tool_pages],
    position="hidden",
)
render_common_style()
render_language_selector()
selected_page.run()
render_scroll_reset(selected_page.url_path)
