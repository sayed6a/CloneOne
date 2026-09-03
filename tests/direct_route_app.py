"""Streamlit test fixture that makes one direct-tool renderer the default page."""

from __future__ import annotations

from functools import partial

import streamlit as st

from cloneone.public_tools import public_tools
from cloneone.ui.direct_tool_page import render_direct_tool_page


def _home_stub() -> None:
    st.write("CloneOne test home")


def _route_stub(slug: str) -> None:
    st.write(slug)


def _basic_tools_stub() -> None:
    st.write("All Basic Tools")


PAGES: dict[str, object] = {}


def _selected_direct_route() -> None:
    slug = st.session_state.get("direct_route_slug_v2180", "orf-finder")
    render_direct_tool_page(slug, PAGES)


selected_page = st.Page(
    _selected_direct_route,
    title="Direct route smoke fixture",
    url_path="direct-route-smoke",
    default=True,
)
home_page = st.Page(_home_stub, title="Home", url_path="home")
basic_tools_page = st.Page(_basic_tools_stub, title="All Basic Tools", url_path="basic-tools")
route_pages = [
    st.Page(
        partial(_route_stub, tool.slug),
        title=tool.page_title,
        url_path=tool.slug,
    )
    for tool in public_tools()
]
PAGES["home"] = home_page
PAGES["basic-tools"] = basic_tools_page
PAGES.update({tool.slug: page for tool, page in zip(public_tools(), route_pages, strict=True)})

navigation = st.navigation(
    [selected_page, home_page, basic_tools_page, *route_pages],
    position="hidden",
)
navigation.run()
