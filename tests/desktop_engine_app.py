"""Streamlit test fixture: one desktop route, chosen by session state, as the Mac app shows it."""

from __future__ import annotations

import streamlit as st

from cloneone.public_tools import public_tools
from cloneone.ui.desktop_pages import check_desktop_access, render_desktop_route


def _stub() -> None:
    st.write("stub")


PAGES: dict[str, object] = {
    tool.slug: st.Page(_stub, title=tool.page_title, url_path=tool.slug) for tool in public_tools()
}


def _selected_route() -> None:
    if check_desktop_access():
        render_desktop_route(st.session_state.get("desktop_route_fixture", "orf-finder"), PAGES)


selected_page = st.Page(
    _selected_route,
    title="Desktop route fixture",
    url_path="desktop-route-fixture",
    default=True,
)
st.navigation([selected_page, *PAGES.values()], position="hidden").run()
