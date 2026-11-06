"""Evidence-linked, read-only Scientific Guides for CloneOne."""

from __future__ import annotations

from cloneone.ui.i18n import st
from cloneone.ui.navigation_state import request_top

from cloneone.services.scientific_guides import (
    CLONING,
    CRISPR,
    GUIDE_PAGE_DESCRIPTIONS,
    GUIDE_PAGE_NOTICE,
    GUIDE_READ_ONLY_NOTE,
    GUIDE_SUPPORT_NOTE,
    INTEGRATION,
    GuideArticle,
    guide_catalog_caption,
    guide_list_sections,
    guide_support_status,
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


def _render_article(article: GuideArticle) -> None:
    st.markdown(f"## {article.title}")
    st.caption(f"{article.category} · article {article.article_id} · version {article.version}")
    st.write(article.summary)
    st.markdown(f"**Principle:** {article.principle}")

    status, instructions = guide_support_status(article)
    st.markdown("### CloneOne support")
    st.markdown(f"**Status:** {status}")
    st.write(instructions)
    st.caption(GUIDE_SUPPORT_NOTE)

    fact_columns = st.columns(2)
    for index, (name, value) in enumerate(article.facts):
        fact_columns[index % 2].markdown(f"**{name}**")
        fact_columns[index % 2].write(value)

    sections = guide_list_sections(article)
    left, right = st.columns(2)
    with left:
        for heading, values in sections[:3]:
            _render_list(heading, values)
    with right:
        for heading, values in sections[3:]:
            _render_list(heading, values)

    st.warning(article.warning)
    st.markdown("### Citations and supporting evidence")
    for reference in article.references:
        st.markdown(f"- [{reference.citation}]({reference.url})")
        st.caption(f"Supports: {reference.supports} · {reference.source_role}")


def render_scientific_guide(guide_type: str) -> None:
    st.subheader(guide_type)
    st.write(GUIDE_PAGE_DESCRIPTIONS[guide_type])
    st.info(GUIDE_PAGE_NOTICE)
    st.caption(guide_catalog_caption(guide_type))

    articles = search_guides(guide_type=guide_type)
    labels = {article.title: article for article in articles}
    selected_title = st.selectbox(
        "Select strategy",
        tuple(labels),
        key=f"scientific_guide_{_slug(guide_type)}_strategy_v2160",
        on_change=request_top,
    )
    _render_article(labels[selected_title])
    st.caption(GUIDE_READ_ONLY_NOTE)


def render_cloning_strategy_guide() -> None:
    render_scientific_guide(CLONING)


def render_genome_integration_guide() -> None:
    render_scientific_guide(INTEGRATION)


def render_crispr_system_guide() -> None:
    render_scientific_guide(CRISPR)
