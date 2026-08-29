"""Unified Basic Tools workspace shell for CloneOne Stage 2."""

from __future__ import annotations

import hashlib

import streamlit as st

from cloneone import __version__
from cloneone.deployment import clear_all_session_data
from cloneone.ui.biological_parts_database import render_biological_parts_database_tool
from cloneone.ui.complement_reverse import render_complement_reverse_tool
from cloneone.ui.crispr_guide_finder import render_crispr_guide_finder_tool
from cloneone.ui.design_plasmid import render_design_plasmid_tool
from cloneone.ui.design_primers import render_design_primers_tool
from cloneone.ui.orf_finder import render_orf_finder_tool
from cloneone.ui.plasmid_mapper import render_plasmid_mapper_tool
from cloneone.ui.restriction_mapper import render_restriction_mapper_tool
from cloneone.ui.scientific_guides import (
    render_cloning_strategy_guide,
    render_crispr_system_guide,
    render_genome_integration_guide,
)
from cloneone.ui.translate import render_translate_tool

BASIC_TOOL_GROUPS = (
    ("Sequence Analysis", ("ORF Finder", "Translate", "Complement and Reverse")),
    ("Primers and Mapping", ("Design Primers", "Restriction Mapper", "Plasmid Mapper")),
    (
        "Molecular Design",
        ("Design Plasmid", "CRISPR-Cas Guide RNA and PAM Finder"),
    ),
)
SCIENTIFIC_GUIDE_ITEMS = (
    "Cloning Strategy Guide",
    "Genome Integration Guide",
    "CRISPR-Cas System Guide",
)
DATABASE_ITEMS = ("Biological Parts Database",)
BASIC_TOOL_ITEMS = (
    *(item for _, items in BASIC_TOOL_GROUPS for item in items),
    *SCIENTIFIC_GUIDE_ITEMS,
    *DATABASE_ITEMS,
)
IMPLEMENTED_TOOLS = frozenset(
    {
        "ORF Finder",
        "Translate",
        "Complement and Reverse",
        "Design Primers",
        "Restriction Mapper",
        "Plasmid Mapper",
        "Design Plasmid",
        "CRISPR-Cas Guide RNA and PAM Finder",
        "Cloning Strategy Guide",
        "Genome Integration Guide",
        "CRISPR-Cas System Guide",
        "Biological Parts Database",
    }
)

TOOL_STAGE = {
    "ORF Finder": "Stage 4",
    "Translate": "Stage 4",
    "Complement and Reverse": "Stage 3",
    "Design Primers": "Stage 6",
    "Restriction Mapper": "Stage 5",
    "Plasmid Mapper": "Stage 5",
    "Design Plasmid": "Stage 7",
    "CRISPR-Cas Guide RNA and PAM Finder": "Stage 8",
    "Cloning Strategy Guide": "Stage 9",
    "Genome Integration Guide": "Stage 9",
    "CRISPR-Cas System Guide": "Stage 9",
    "Biological Parts Database": "Stage 7",
}

TOOL_DESCRIPTIONS = {
    "ORF Finder": "Six-frame open-reading-frame discovery and evidence-based candidate ranking.",
    "Translate": "Frame-aware DNA/RNA translation with codon-aligned inspection.",
    "Complement and Reverse": "Complement, reverse and reverse-complement sequence operations.",
    "Design Primers": "Detection, cloning, qPCR, TaqMan and sequencing primer workflows.",
    "Restriction Mapper": "Restriction-site mapping, filtering and general digestion analysis.",
    "Plasmid Mapper": "Circular and linear annotated sequence maps with validated exports.",
    "Design Plasmid": "Host-aware construct assembly using curated biological parts.",
    "CRISPR-Cas Guide RNA and PAM Finder": "Effector-specific guide and PAM/PFS discovery.",
    "Cloning Strategy Guide": "Evidence-backed comparison of cloning strategies and constraints.",
    "Genome Integration Guide": "Organism-aware integration strategies and validation guidance.",
    "CRISPR-Cas System Guide": "CRISPR system selection, targeting rules and limitations.",
    "Biological Parts Database": "Curated, versioned records for parts, vectors and compatibility evidence.",
}


def _return_to_showcase() -> None:
    clear_all_session_data(st.session_state, preserve_navigation=False)
    st.session_state["cloneone_surface_v2137"] = "showcase"
    st.session_state["showcase_top_nav_v2137"] = "Home"


def _open_cloning_tool(label: str) -> None:
    clear_all_session_data(st.session_state, preserve_navigation=False)
    st.session_state["cloneone_surface_v2137"] = "tools"
    st.session_state["cloneone_tools_workspace_v2150"] = "cloning"
    st.session_state["workflow_tabs"] = label


def _select_tool(label: str) -> None:
    if st.session_state.get("basic_tools_active_v2137") != label:
        clear_all_session_data(st.session_state, preserve_navigation=True)
    st.session_state["basic_tools_active_v2137"] = label


def _clear_session() -> None:
    clear_all_session_data(st.session_state, preserve_navigation=True)
    st.session_state["cloneone_session_notice_v2140"] = (
        "All uploaded files, pasted sequences and calculated results were cleared from this session."
    )


def _tool_key(label: str) -> str:
    return hashlib.sha1(label.encode("utf-8")).hexdigest()[:10]


def _render_sidebar() -> str:
    active = st.session_state.get("basic_tools_active_v2137", "ORF Finder")
    if active not in IMPLEMENTED_TOOLS:
        active = "ORF Finder"
        st.session_state["basic_tools_active_v2137"] = active

    with st.sidebar:
        st.markdown(f"## CloneOne {__version__}")
        st.caption("Tools workspace · Basic Tools")
        st.caption("Public research beta · no login · memory-only session")
        st.button(
            "Back to Home",
            icon=":material/arrow_back:",
            width="stretch",
            key="basic_tools_back_v2137",
            on_click=_return_to_showcase,
        )
        st.button(
            "Clear all session data",
            icon=":material/delete_sweep:",
            width="stretch",
            key="basic_tools_clear_session_v2140",
            on_click=_clear_session,
            help="Clears pasted/uploaded sequences, calculations and download data from this browser session.",
        )
        st.divider()

        st.markdown("### Basic Tools")
        for heading, items in BASIC_TOOL_GROUPS:
            st.markdown(f"**{heading}**")
            for label in items:
                unavailable = label not in IMPLEMENTED_TOOLS
                st.button(
                    label,
                    type="primary" if active == label else "secondary",
                    width="stretch",
                    key=f"basic_tool_nav_{_tool_key(label)}_v2137",
                    on_click=_select_tool,
                    args=(label,),
                    disabled=unavailable,
                    help=(None if label in IMPLEMENTED_TOOLS else f"Scheduled for {TOOL_STAGE[label]} after scientific validation."),
                )

        st.markdown("### Cloning Tools")
        st.button(
            "Cloning Workflow",
            width="stretch",
            key="basic_open_cloning_workflow_v2150",
            on_click=_open_cloning_tool,
            args=("GOI Optimization Tool",),
        )

        st.markdown("### Scientific Guides")
        for label in SCIENTIFIC_GUIDE_ITEMS:
            st.button(
                label,
                type="primary" if active == label else "secondary",
                width="stretch",
                key=f"basic_tool_nav_{_tool_key(label)}_v2137",
                on_click=_select_tool,
                args=(label,),
            )

        st.markdown("### Databases")
        for label in DATABASE_ITEMS:
            st.button(
                label,
                type="primary" if active == label else "secondary",
                width="stretch",
                key=f"basic_tool_nav_{_tool_key(label)}_v2137",
                on_click=_select_tool,
                args=(label,),
            )

        st.markdown("### Post-application Tools")
        st.button(
            "Sequenced Construct Validation",
            width="stretch",
            key="basic_open_sequenced_validation_v2150",
            on_click=_open_cloning_tool,
            args=("Sequenced Construct Validation",),
        )
    return st.session_state.get("basic_tools_active_v2137", active)


def render_basic_tools_workspace() -> None:
    notice = st.session_state.pop("cloneone_session_notice_v2140", None)
    if notice:
        st.success(notice)
    active = _render_sidebar()
    if active == "Complement and Reverse":
        render_complement_reverse_tool()
        return
    if active == "ORF Finder":
        render_orf_finder_tool()
        return
    if active == "Translate":
        render_translate_tool()
        return
    if active == "Design Primers":
        render_design_primers_tool()
        return
    if active == "Restriction Mapper":
        render_restriction_mapper_tool()
        return
    if active == "Plasmid Mapper":
        render_plasmid_mapper_tool()
        return
    if active == "Design Plasmid":
        render_design_plasmid_tool()
        return
    if active == "CRISPR-Cas Guide RNA and PAM Finder":
        render_crispr_guide_finder_tool()
        return
    if active == "Cloning Strategy Guide":
        render_cloning_strategy_guide()
        return
    if active == "Genome Integration Guide":
        render_genome_integration_guide()
        return
    if active == "CRISPR-Cas System Guide":
        render_crispr_system_guide()
        return
    if active == "Biological Parts Database":
        render_biological_parts_database_tool()
        return

    st.subheader(active)
    st.info(
        f"{active} is scheduled for {TOOL_STAGE[active]} and remains unavailable until its "
        "scientific implementation and validation gate are complete."
    )
    with st.container(border=True):
        st.markdown("### Planned capability")
        st.write(TOOL_DESCRIPTIONS[active])
        st.markdown("### Public beta status")
        st.markdown(
            "- Navigation and workspace placement are active.\n"
            "- Scientific inputs, calculations and exports are intentionally disabled.\n"
            "- Later stages will continue using the shared sequence and result contracts introduced in 2.13.6."
        )
    st.caption(
        "CloneOne will not present placeholder output as a scientific result. Each tool becomes active "
        "only after its evidence, implementation and validation gate is complete."
    )
