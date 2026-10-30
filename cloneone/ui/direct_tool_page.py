"""Shared public shell for stable direct CloneOne tool routes."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from cloneone.ui.i18n import st

from cloneone import __version__
from cloneone.analytics import record_public_tool_event
from cloneone.deployment import clear_all_session_data
from cloneone.public_tools import (
    PublicTool,
    public_tool_by_id,
    public_tool_by_slug,
    resolve_public_tool_handler,
)
from cloneone.ui.basic_style import render_basic_tools_css
from cloneone.desktop_bridge import desktop_mode


def _clear_direct_tool() -> None:
    # Rotate the uploader widget as well as clearing its parsed result.  Without
    # the one-shot hint the browser can keep the previous file object selected
    # while the rest of the direct page has already reset.
    clear_all_session_data(
        st.session_state,
        preserve_navigation=False,
        show_empty_uploader=True,
    )
    st.session_state["cloneone_direct_route_notice_v2180"] = (
        "All uploaded files, pasted sequences and calculated results were cleared from this session."
    )


def _render_direct_sidebar(
    tool: PublicTool,
    navigation_pages: Mapping[str, Any],
) -> None:
    with st.sidebar:
        st.markdown(f"## CloneOne {__version__}")
        st.caption("Direct public tool · no login · memory-only session")
        st.page_link(
            navigation_pages["home"],
            label="Back to Home",
            icon=":material/home:",
            width="stretch",
        )
        if "basic-tools" in navigation_pages:
            st.page_link(
                navigation_pages["basic-tools"],
                label="All Basic Tools",
                icon=":material/apps:",
                width="stretch",
            )
        st.button(
            "Clear all session data",
            icon=":material/delete_sweep:",
            width="stretch",
            key=f"direct_clear_{tool.slug}_v2180",
            on_click=_clear_direct_tool,
        )
        st.divider()
        st.markdown("### Related tools")
        for related_id in tool.related_tool_ids:
            related = public_tool_by_id(related_id)
            st.page_link(
                navigation_pages[related.slug],
                label=related.display_name,
                width="stretch",
            )


def _render_public_context(tool: PublicTool) -> None:
    st.caption(f"Direct access · {tool.category} · CloneOne {__version__}")
    st.markdown(f"# {tool.display_name}")
    st.write(tool.summary)
    st.caption(
        "This page uses the same validated scientific service and output workflow as the "
        "corresponding tool inside CloneOne. Input sequences are not placed in the URL or metadata."
    )
    with st.expander("Inputs, outputs and scientific basis", expanded=False):
        input_text = "\n".join(f"- {value}" for value in tool.input_summary)
        output_text = "\n".join(f"- {value}" for value in tool.output_summary)
        st.markdown(f"### Inputs\n{input_text}\n\n### Outputs\n{output_text}")
        if tool.references:
            st.markdown("### Scientific basis")
            for reference in tool.references:
                st.markdown(f"- [{reference.label}]({reference.url})")


def _render_related_tools(tool: PublicTool, navigation_pages: Mapping[str, Any]) -> None:
    st.divider()
    st.markdown("## Related CloneOne tools")
    columns = st.columns(len(tool.related_tool_ids), gap="small")
    for column, related_id in zip(columns, tool.related_tool_ids, strict=True):
        related = public_tool_by_id(related_id)
        with column:
            st.page_link(
                navigation_pages[related.slug],
                label=related.display_name,
                icon=":material/arrow_forward:",
                width="stretch",
            )


def render_direct_tool_page(slug: str, navigation_pages: Mapping[str, Any]) -> None:
    render_basic_tools_css()
    tool = public_tool_by_slug(slug)
    if tool.tool_id in {"rna_expression_cloning", "rna_final_construct_validation"}:
        st.session_state['rna_workflow_navigation_pages'] = {
            'cloning': navigation_pages['rna-expression-cloning'],
            'final': navigation_pages['rna-final-construct-validation'],
        }
        if st.session_state.get('rna_workflow_direct_slug') != slug:
            st.session_state['rna_workflow_stage'] = 'final' if tool.tool_id == 'rna_final_construct_validation' else 'cloning'
            st.session_state['rna_workflow_direct_slug'] = slug
    else:
        st.session_state.pop('rna_workflow_navigation_pages', None)
        st.session_state.pop('rna_workflow_direct_slug', None)
    # In CloneOne for Mac the window already provides navigation, the tool's name
    # and the library, so the public sidebar, header and related links are left out.
    desktop = desktop_mode()
    if not desktop:
        _render_direct_sidebar(tool, navigation_pages)
    notice = st.session_state.pop("cloneone_direct_route_notice_v2180", None)
    if notice:
        st.success(notice)
    if not desktop:
        record_public_tool_event(
            "direct_tool_view",
            tool_id=tool.tool_id,
            state=st.session_state,
        )
        _render_public_context(tool)
    handler = resolve_public_tool_handler(tool.handler_id)
    handler()
    if not desktop:
        _render_related_tools(tool, navigation_pages)
