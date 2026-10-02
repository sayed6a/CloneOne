"""Purpose-based entry to CloneOne's existing scientific tools.

This module contains presentation and routing metadata only. It does not create
projects, run analyses or claim that the planned specialist workflows exist.
Tool launches use the same callback and session lifecycle as the Tools page.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from cloneone.ui.i18n import st
from cloneone.ui.navigation_state import TOP_KEY, change_view


@dataclass(frozen=True)
class WorkspaceIntent:
    identifier: str
    title: str
    description: str
    action: str
    workspace: str
    target: str
    limitation: str = ""


WORKSPACE_INTENTS = (
    WorkspaceIntent(
        "clone", "Clone & assemble",
        "Prepare an insert, choose a cloning strategy and inspect the final construct.",
        "Open cloning workflow", "cloning", "GOI Cloning Tool",
    ),
    WorkspaceIntent(
        "protein", "Protein expression",
        "Review the GOI and expression context before preparing an expression construct.",
        "Prepare protein expression", "cloning", "GOI Optimization Tool",
    ),
    WorkspaceIntent(
        "rna", "RNA expression",
        "Start with the RNA source and class, then prepare and review its expression cassette.",
        "Prepare RNA expression", "cloning", "RNA Expression Cloning",
    ),
    WorkspaceIntent(
        "antibody", "Antibody expression",
        "Use the existing protein analysis tool to inspect an individual antibody-chain sequence.",
        "Analyze an individual chain", "basic", "Protein Sequence Analysis",
        "Coordinated antibody-chain design and pairing checks are not available yet.",
    ),
    WorkspaceIntent(
        "genome", "Genome editing & recombination",
        "Review genome-integration strategies and the checks needed for the intended change.",
        "Review integration strategies", "guide", "Genome Integration Guide",
        "This opens a scientific guide; it does not generate or validate an edited allele.",
    ),
    WorkspaceIntent(
        "multigene", "Multigene systems",
        "Illustrate the arrangement of genes and features with the existing map tool.",
        "Illustrate a gene set", "basic", "Illustrate Plasmid/Vector/Multiple CDS",
        "Coordinated multigene assembly and expression checks are not available yet.",
    ),
)


def render_workspace(
    open_tool: Callable[..., None],
    open_guide: Callable[[str], None],
) -> None:
    """Render usable entry points, with explicit limits on partial workflows."""
    st.markdown("# What do you want to build?")
    st.write(
        "Choose a purpose to open the relevant CloneOne tools. You can also review an "
        "existing sequence or create a publication figure directly."
    )
    st.caption("Download any results you want to keep before opening another tool.")

    for start in range(0, len(WORKSPACE_INTENTS), 3):
        columns = st.columns(3, gap="medium")
        for column, intent in zip(columns, WORKSPACE_INTENTS[start:start + 3], strict=False):
            with column, st.container(border=True, key=f"workspace_card_{intent.identifier}"):
                st.markdown(f"### {intent.title}")
                st.write(intent.description)
                if intent.limitation:
                    st.caption(intent.limitation)
                st.button(
                    intent.action,
                    key=f"workspace_start_{intent.identifier}",
                    type="secondary" if intent.limitation else "primary",
                    width="stretch",
                    on_click=open_guide if intent.workspace == "guide" else open_tool,
                    args=(intent.target,) if intent.workspace == "guide" else (
                        intent.workspace, intent.target,
                    ),
                )

    st.markdown("## Direct access")
    figure, review, sequence = st.columns(3, gap="medium")
    with figure, st.container(border=True):
        st.markdown("### Figure Studio")
        st.write("Create circular or linear maps and illustrate multiple genes.")
        st.button(
            "Open Figure Studio", key="workspace_figure_studio", width="stretch",
            on_click=open_tool, args=("basic", "Illustrate Plasmid/Vector/Multiple CDS"),
        )
    with review, st.container(border=True):
        st.markdown("### Review an existing construct")
        st.write("Open the current final-construct review and annotation tools.")
        st.button(
            "Open construct review", key="workspace_construct_review", width="stretch",
            on_click=open_tool, args=("cloning", "Final Construct Validation"),
        )
    with sequence, st.container(border=True):
        st.markdown("### Sequence Review")
        st.write("Choose DNA, protein, RNA, primer or mapping tools from the complete Tools list.")
        st.button(
            "Browse analysis tools", key="workspace_sequence_review", width="stretch",
            on_click=change_view, args=(TOP_KEY, "Tools"),
        )
