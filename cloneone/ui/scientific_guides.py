"""Evidence-linked, read-only Scientific Guides for CloneOne."""

from __future__ import annotations

from cloneone.ui.i18n import st
from cloneone.ui.navigation_state import request_top

from cloneone.services.scientific_guides import (
    CLONING,
    CRISPR,
    GUIDE_CATALOG_RELEASE,
    GUIDE_CATALOG_REVIEW_STATUS,
    INTEGRATION,
    GuideArticle,
    guide_catalog_manifest,
    search_guides,
)


def _slug(guide_type: str) -> str:
    return {
        CLONING: "cloning",
        INTEGRATION: "integration",
        CRISPR: "crispr_system",
    }[guide_type]


def _render_list(heading: str, values: tuple[str, ...]) -> None:
    st.markdown(f"#### {heading}")
    st.markdown("\n".join(f"- {value}" for value in values))


def _cloneone_support(article: GuideArticle) -> tuple[str, str]:
    renamed = {
        "Restriction Mapper": "Find Restriction Sites & Map",
        "Plasmid Mapper": "Illustrate Plasmid/Vector/Multiple CDS",
        "Design Plasmid": "Design and Generate Plasmid/Vector",
    }
    tools = tuple(renamed.get(tool, tool) for tool in article.compatible_tools)
    if not tools:
        return (
            "Educational reference only",
            "CloneOne currently explains this strategy but does not implement a validated calculation for it.",
        )
    return (
        "Partially supported by validated calculations",
        "Within CloneOne, the relevant calculations are located under Tools → Basic Tools: "
        + ", ".join(tools)
        + ". Select settings manually and review the evidence and limitations shown with each result.",
    )


def _render_article(article: GuideArticle) -> None:
    st.markdown(f"## {article.title}")
    st.caption(f"{article.category} · article {article.article_id} · version {article.version}")
    st.write(article.summary)
    st.markdown(f"**Principle:** {article.principle}")

    status, instructions = _cloneone_support(article)
    st.markdown("### CloneOne support")
    st.markdown(f"**Status:** {status}")
    st.write(instructions)
    st.caption("This guide does not launch a tool, transfer data or create an experimental design.")

    fact_columns = st.columns(2)
    for index, (name, value) in enumerate(article.facts):
        fact_columns[index % 2].markdown(f"**{name}**")
        fact_columns[index % 2].write(value)

    left, right = st.columns(2)
    with left:
        _render_list("Components", article.components)
        _render_list("Workflow overview", article.workflow)
        _render_list("Use cases", article.use_cases)
    with right:
        _render_list("Advantages", article.advantages)
        _render_list("Limitations", article.limitations)
        _render_list("Validation", article.validation)

    st.warning(article.warning)
    st.markdown("### Citations and supporting evidence")
    for reference in article.references:
        st.markdown(f"- [{reference.citation}]({reference.url})")
        st.caption(f"Supports: {reference.supports} · {reference.source_role}")


def render_scientific_guide(guide_type: str) -> None:
    descriptions = {
        CLONING: "Select one established cloning strategy and read its junction constraints, validation needs and evidence.",
        INTEGRATION: "Select one genome-integration strategy and review organism context, failure modes and validation requirements.",
        CRISPR: "Select one CRISPR-Cas system and review its targeting rules, experimental context and limitations.",
    }
    st.subheader(guide_type)
    st.write(descriptions[guide_type])
    st.info(
        "Educational and planning reference only. Choose a strategy manually, consult the cited sources "
        "and use an organism- and institution-approved protocol before experimental work."
    )
    manifest = guide_catalog_manifest()
    st.caption(
        f"Catalog {GUIDE_CATALOG_RELEASE} · {manifest['guide_counts'][guide_type]} strategies · "
        f"{GUIDE_CATALOG_REVIEW_STATUS}"
    )

    articles = search_guides(guide_type=guide_type)
    labels = {article.title: article for article in articles}
    selected_title = st.selectbox(
        "Select strategy",
        tuple(labels),
        key=f"scientific_guide_{_slug(guide_type)}_strategy_v2160",
        on_change=request_top,
    )
    _render_article(labels[selected_title])
    st.caption(
        "The guide is read-only: no comparison, search, ranking, save, download, AI hand-off or tool-launch action is provided."
    )


def render_cloning_strategy_guide() -> None:
    render_scientific_guide(CLONING)


def render_genome_integration_guide() -> None:
    render_scientific_guide(INTEGRATION)


def render_crispr_system_guide() -> None:
    render_scientific_guide(CRISPR)
