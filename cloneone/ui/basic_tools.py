"""Unified Basic Tools workspace shell for CloneOne Stage 2."""

from __future__ import annotations

import hashlib

import streamlit as st

from cloneone import __version__
from cloneone.deployment import clear_all_session_data
from cloneone.public_tools import (
    BASIC_TOOL_DOMAINS,
    basic_tool_domains,
    basic_tool_groups,
    canonical_basic_tool_label,
)
from cloneone.ui.basic_style import render_basic_tools_css
from cloneone.ui.complement_reverse import render_complement_reverse_tool
from cloneone.ui.crispr_guide_finder import render_crispr_guide_finder_tool
from cloneone.ui.design_plasmid import render_design_plasmid_tool
from cloneone.ui.design_primers import render_design_primers_tool
from cloneone.ui.eukaryotic_tools import (
    render_eukaryotic_cassette_tool,
    render_eukaryotic_sequence_tool,
    render_protein_targeting_tool,
)
from cloneone.ui.orf_finder import render_orf_finder_tool
from cloneone.ui.plasmid_mapper import render_plasmid_mapper_tool
from cloneone.ui.protein_analysis import render_protein_analysis_tool
from cloneone.ui.rna_tools import (
    render_eukaryotic_rna_sequence_analysis_tool,
    render_prokaryotic_rna_sequence_analysis_tool,
)
from cloneone.ui.restriction_mapper import render_restriction_mapper_tool
from cloneone.ui.scientific_guides import (
    render_cloning_strategy_guide,
    render_crispr_system_guide,
    render_genome_integration_guide,
)
from cloneone.ui.translate import render_translate_tool

BASIC_TOOL_GROUPS = tuple(
    (heading, tuple(tool.display_name for tool in tools)) for heading, tools in basic_tool_groups()
)
BASIC_TOOL_GROUPS_BY_DOMAIN = {
    domain: tuple(
        (heading, tuple(tool.display_name for tool in tools)) for heading, tools in groups
    )
    for domain, groups in basic_tool_domains()
}
BASIC_TOOL_ITEMS = (
    *dict.fromkeys(
        item
        for groups in BASIC_TOOL_GROUPS_BY_DOMAIN.values()
        for _, items in groups
        for item in items
    ),
)
IMPLEMENTED_TOOLS = frozenset(
    {
        "ORF Finder",
        "Translate",
        "Protein Sequence Analysis",
        "Complement and Reverse",
        "Design Primers",
        "Find Restriction Sites & Map",
        "Illustrate Plasmid/Vector/Multiple CDS",
        "Design and Generate Plasmid/Vector",
        "CRISPR-Cas Guide RNA and PAM Finder",
        "Eukaryotic CDS & Transcript Analysis",
        "Protein Targeting & Secretion Analysis",
        "Eukaryotic Expression Cassette Validator",
        "RNA Sequence Analysis",
        "Cloning Strategy Guide",
        "Genome Integration Guide",
        "CRISPR-Cas System Guide",
    }
)

TOOL_STAGE = {
    "ORF Finder": "Stage 4",
    "Translate": "Stage 4",
    "Protein Sequence Analysis": "Stage 10",
    "Complement and Reverse": "Stage 3",
    "Design Primers": "Stage 6",
    "Find Restriction Sites & Map": "Stage 5",
    "Illustrate Plasmid/Vector/Multiple CDS": "Stage 5",
    "Design and Generate Plasmid/Vector": "Stage 7",
    "CRISPR-Cas Guide RNA and PAM Finder": "Stage 8",
    "Eukaryotic CDS & Transcript Analysis": "Eukaryotic analysis",
    "Protein Targeting & Secretion Analysis": "Eukaryotic analysis",
    "Eukaryotic Expression Cassette Validator": "Eukaryotic analysis",
}

TOOL_DESCRIPTIONS = {
    "ORF Finder": "Six-frame open-reading-frame discovery and evidence-based candidate ranking.",
    "Translate": "Complete six-frame DNA translation with selected-frame hand-off.",
    "Protein Sequence Analysis": (
        "Host-aware protein identity, motif, domain-evidence and soluble-expression profiling."
    ),
    "Complement and Reverse": "Complement, reverse and reverse-complement sequence operations.",
    "Design Primers": "Detection, cloning, qPCR, TaqMan and sequencing primer workflows.",
    "Find Restriction Sites & Map": "Whole-sequence restriction-site mapping and in-silico digest.",
    "Illustrate Plasmid/Vector/Multiple CDS": (
        "Circular and linear annotated sequence illustrations with validated exports."
    ),
    "Design and Generate Plasmid/Vector": (
        "Host-aware construct assembly using only user-supplied backbones and components."
    ),
    "CRISPR-Cas Guide RNA and PAM Finder": "Effector-specific guide and PAM/PFS discovery.",
    "Eukaryotic CDS & Transcript Analysis": (
        "Raw/annotated exon-intron models, joined CDSs, GenPept processing annotations and manual translation."
    ),
    "Protein Targeting & Secretion Analysis": (
        "Transparent targeting, secretion and processing-motif screening for proteins."
    ),
    "Eukaryotic Expression Cassette Validator": (
        "Purpose-aware validation of annotated mammalian, insect and yeast expression cassettes."
    ),
    "RNA Sequence Analysis": (
        "Domain-specific RNA classification, evidence, structure options and RNA-expression hand-off."
    ),
}


def _return_to_tools() -> None:
    domain = st.session_state.get("basic_tools_domain_v2190", BASIC_TOOL_DOMAINS[0])
    clear_all_session_data(st.session_state, preserve_navigation=False)
    st.session_state["cloneone_surface_v2137"] = "showcase"
    st.session_state["showcase_top_nav_v2137"] = "Tools"
    st.session_state["showcase_basic_domain_v2190"] = domain


def _open_cloning_tool(label: str) -> None:
    clear_all_session_data(st.session_state, preserve_navigation=False)
    st.session_state["cloneone_surface_v2137"] = "tools"
    st.session_state["cloneone_tools_workspace_v2150"] = "cloning"
    st.session_state["workflow_tabs"] = label


def _select_tool(label: str) -> None:
    label = canonical_basic_tool_label(label)
    if st.session_state.get("basic_tools_active_v2137") != label:
        clear_all_session_data(st.session_state, preserve_navigation=True)
    st.session_state["basic_tools_active_v2137"] = label


def _clear_session() -> None:
    clear_all_session_data(
        st.session_state,
        preserve_navigation=True,
        show_empty_uploader=True,
    )
    st.session_state["cloneone_session_notice_v2140"] = (
        "All uploaded files, pasted sequences and calculated results were cleared from this session."
    )


def _tool_key(label: str) -> str:
    return hashlib.sha1(label.encode("utf-8")).hexdigest()[:10]


def _render_sidebar() -> str:
    with st.sidebar:
        st.markdown(f"## CloneOne {__version__}")
        st.caption("Tools workspace · Basic Tools")
        st.caption("Public research beta · no login · memory-only session")
        st.button(
            "Back to Tools",
            icon=":material/arrow_back:",
            width="stretch",
            key="basic_tools_back_v2137",
            on_click=_return_to_tools,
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
        domain_key = "basic_tools_domain_v2190"
        if st.session_state.get(domain_key) not in BASIC_TOOL_DOMAINS:
            st.session_state[domain_key] = BASIC_TOOL_DOMAINS[0]
        domain = st.segmented_control(
            "Biological group",
            BASIC_TOOL_DOMAINS,
            key=domain_key,
            width="stretch",
        )
        if domain not in BASIC_TOOL_DOMAINS:
            domain = BASIC_TOOL_DOMAINS[0]
        groups = BASIC_TOOL_GROUPS_BY_DOMAIN[domain]
        domain_items = tuple(item for _, items in groups for item in items)
        active = canonical_basic_tool_label(
            st.session_state.get("basic_tools_active_v2137", domain_items[0])
        )
        if active not in domain_items or active not in IMPLEMENTED_TOOLS:
            active = domain_items[0]
        st.session_state["basic_tools_active_v2137"] = active
        st.caption(
            "Independent bacterial sequence and vector tools."
            if domain == "Prokaryotic Analysis"
            else "Mammalian, insect, yeast and Pichia-oriented tools."
        )
        for heading, items in groups:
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
                    help=(
                        None
                        if label in IMPLEMENTED_TOOLS
                        else f"Scheduled for {TOOL_STAGE[label]} after scientific validation."
                    ),
                )

    return active


def render_basic_tools_workspace() -> None:
    render_basic_tools_css()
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
    if active == "Protein Sequence Analysis":
        domain = st.session_state.get("basic_tools_domain_v2190", BASIC_TOOL_DOMAINS[0])
        render_protein_analysis_tool(
            biological_domain="eukaryotic" if domain == "Eukaryotic Analysis" else "prokaryotic"
        )
        return
    if active == "RNA Sequence Analysis":
        domain = st.session_state.get("basic_tools_domain_v2190", BASIC_TOOL_DOMAINS[0])
        if domain == "Eukaryotic Analysis":
            render_eukaryotic_rna_sequence_analysis_tool()
        else:
            render_prokaryotic_rna_sequence_analysis_tool()
        return
    if active == "Design Primers":
        render_design_primers_tool()
        return
    if active == "Find Restriction Sites & Map":
        render_restriction_mapper_tool()
        return
    if active == "Illustrate Plasmid/Vector/Multiple CDS":
        render_plasmid_mapper_tool()
        return
    if active == "Design and Generate Plasmid/Vector":
        render_design_plasmid_tool()
        return
    if active == "CRISPR-Cas Guide RNA and PAM Finder":
        render_crispr_guide_finder_tool()
        return
    if active == "Eukaryotic CDS & Transcript Analysis":
        render_eukaryotic_sequence_tool()
        return
    if active == "Protein Targeting & Secretion Analysis":
        render_protein_targeting_tool()
        return
    if active == "Eukaryotic Expression Cassette Validator":
        render_eukaryotic_cassette_tool()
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
