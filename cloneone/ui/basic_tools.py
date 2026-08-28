"""Unified Basic Tools workspace shell for CloneOne Stage 2."""

from __future__ import annotations

import hashlib

import streamlit as st

from cloneone import __version__
from cloneone.auth import development_auth_bypass
from cloneone.ui.auth_ui import current_user_label
from cloneone.ui.complement_reverse import render_complement_reverse_tool
from cloneone.ui.orf_finder import render_orf_finder_tool
from cloneone.ui.project_directory import active_project_name, render_project_directory
from cloneone.ui.translate import render_translate_tool

PROJECT_DIRECTORY = "Project Directory"
BASIC_TOOL_GROUPS = (
    ("Project", (PROJECT_DIRECTORY,)),
    ("Sequence Analysis", ("ORF Finder", "Translate", "Complement and Reverse")),
    ("Primers and Mapping", ("Design Primers", "Restriction Mapper", "Plasmid Mapper")),
    (
        "Molecular Design",
        ("Design Plasmid", "CRISPR-Cas Guide RNA and PAM Finder"),
    ),
    (
        "Scientific Guides",
        ("Cloning Strategy Guide", "Genome Integration Guide", "CRISPR-Cas System Guide"),
    ),
    ("Database", ("Biological Parts Database",)),
)
BASIC_TOOL_ITEMS = tuple(item for _, items in BASIC_TOOL_GROUPS for item in items)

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


def _set_state(key: str, value: str) -> None:
    st.session_state[key] = value


def _return_to_showcase() -> None:
    st.session_state["cloneone_surface_v2137"] = "showcase"
    st.session_state["showcase_top_nav_v2137"] = "Tools"


def _tool_key(label: str) -> str:
    return hashlib.sha1(label.encode("utf-8")).hexdigest()[:10]


def _render_sidebar() -> str:
    active = st.session_state.get("basic_tools_active_v2137", PROJECT_DIRECTORY)
    if active not in BASIC_TOOL_ITEMS:
        active = PROJECT_DIRECTORY
        st.session_state["basic_tools_active_v2137"] = active

    with st.sidebar:
        st.markdown(f"## CloneOne {__version__}")
        st.caption("Basic Tools workspace")
        st.caption(f"Signed in as {current_user_label()}")
        st.caption(f"Active project: {active_project_name() or 'None selected'}")
        if development_auth_bypass():
            st.caption("Development authentication bypass is active.")
        else:
            st.button(
                "Log out",
                icon=":material/logout:",
                use_container_width=True,
                key="basic_tools_logout_v2137",
                on_click=st.logout,
            )
        st.button(
            "Back to showcase",
            icon=":material/arrow_back:",
            use_container_width=True,
            key="basic_tools_back_v2137",
            on_click=_return_to_showcase,
        )
        st.divider()

        for heading, items in BASIC_TOOL_GROUPS:
            st.markdown(f"### {heading}")
            for label in items:
                st.button(
                    label,
                    type="primary" if active == label else "secondary",
                    use_container_width=True,
                    key=f"basic_tool_nav_{_tool_key(label)}_v2137",
                    on_click=_set_state,
                    args=("basic_tools_active_v2137", label),
                )
    return st.session_state.get("basic_tools_active_v2137", active)


def render_basic_tools_workspace() -> None:
    active = _render_sidebar()
    if active == PROJECT_DIRECTORY:
        render_project_directory()
        return
    if active == "Complement and Reverse":
        render_complement_reverse_tool()
        return
    if active == "ORF Finder":
        render_orf_finder_tool()
        return
    if active == "Translate":
        render_translate_tool()
        return

    st.subheader(active)
    st.info(
        f"{active} is reserved in the unified Basic Tools workspace and is scheduled for "
        f"{TOOL_STAGE[active]}. No scientific calculation is enabled in this Stage 2 shell "
        "for this reserved tool yet."
    )
    with st.container(border=True):
        st.markdown("### Planned capability")
        st.write(TOOL_DESCRIPTIONS[active])
        st.markdown("### Stage 2 status")
        st.markdown(
            "- Navigation and workspace placement are active.\n"
            "- Scientific inputs, calculations and exports are intentionally disabled.\n"
            "- Later stages will use the shared sequence and result contracts introduced in 2.13.6."
        )
    st.caption(
        "CloneOne will not present placeholder output as a scientific result. Each tool becomes active "
        "only after its evidence, implementation and validation gate is complete."
    )
