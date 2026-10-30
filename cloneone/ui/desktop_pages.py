"""CloneOne tool pages as CloneOne for Mac shows them (desktop mode only).

The Mac window has the toolbar, library and save sheet, so these pages show
only the tool itself: no sidebar, page header, related tools or analytics.
"""

from __future__ import annotations

import runpy
from collections.abc import Mapping
from functools import partial
from pathlib import Path

from cloneone.desktop.tool_catalog import DESKTOP_ONLY_ROUTES
from cloneone.desktop_bridge import check_token, set_current_route
from cloneone.public_tools import public_tools
from cloneone.ui.desktop_style import render_desktop_style
from cloneone.ui.i18n import st

NOTICE = "Open this page from the CloneOne app."
HOME_ROUTE = "desktop-home"
WORKBENCH = Path(__file__).resolve().with_name("workbench.py")
WORKFLOWS = {"cds-expression-cloning": "cds", "sequenced-construct-validation": "verify"}
GUIDES = {
    "guide-cloning-strategy": "render_cloning_strategy_guide",
    "guide-genome-integration": "render_genome_integration_guide",
    "guide-crispr-systems": "render_crispr_system_guide",
}


def check_desktop_access() -> bool:
    """Only the Mac app, which knows this launch's secret token, may open the pages."""
    if check_token(st.query_params.get("token"), st.session_state):
        return True
    st.write(NOTICE)
    return False


def _run_workbench(workflow: str) -> None:
    runpy.run_path(
        str(WORKBENCH),
        init_globals={
            "CLONEONE_EMBEDDED_SHELL": True,
            "CLONEONE_DIRECT_TOOL_ROUTE": True,
            "CLONEONE_DESKTOP_WORKFLOW": workflow,
        },
        run_name="__main__",
    )


def render_desktop_route(route: str, navigation_pages: Mapping[str, object]) -> None:
    set_current_route(st.session_state, route)
    if route in WORKFLOWS:
        _run_workbench(WORKFLOWS[route])
    elif route in GUIDES:
        from cloneone.ui import scientific_guides

        getattr(scientific_guides, GUIDES[route])()
    elif route == HOME_ROUTE:
        st.write("Choose a tool from the CloneOne toolbar.")
    else:
        from cloneone.ui.direct_tool_page import render_direct_tool_page

        render_direct_tool_page(route, navigation_pages)


def run_desktop_app() -> None:
    render_desktop_style()
    if not check_desktop_access():
        st.stop()
    titles = {tool.slug: tool.page_title for tool in public_tools()}
    routes = [*titles, *DESKTOP_ONLY_ROUTES]
    pages: dict[str, object] = {}
    home = st.Page(
        partial(render_desktop_route, HOME_ROUTE, pages),
        title="CloneOne",
        url_path=HOME_ROUTE,
        default=True,
    )
    tool_pages = [
        st.Page(
            partial(render_desktop_route, route, pages),
            title=titles.get(route, route.replace("-", " ").capitalize()),
            url_path=route,
        )
        for route in routes
    ]
    pages["home"] = home
    pages.update(zip(routes, tool_pages, strict=True))
    st.navigation([home, *tool_pages], position="hidden").run()
