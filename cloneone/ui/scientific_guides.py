"""Interactive, memory-only Scientific Guides for CloneOne Stage 9."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from cloneone.deployment import clear_keys
from cloneone.services.scientific_guides import (
    CLONING,
    CRISPR,
    GUIDE_CATALOG_RELEASE,
    GUIDE_CATALOG_REVIEW_STATUS,
    INTEGRATION,
    GuideArticle,
    articles_csv,
    articles_json,
    articles_markdown,
    guide_catalog_manifest,
    search_guides,
)

GUIDE_STATE_PREFIX = "scientific_guide_"


def _slug(guide_type: str) -> str:
    return {
        CLONING: "cloning",
        INTEGRATION: "integration",
        CRISPR: "crispr_system",
    }[guide_type]


def _reset(guide_type: str) -> None:
    clear_keys(st.session_state, prefixes=(f"{GUIDE_STATE_PREFIX}{_slug(guide_type)}_",))


def _send_to_tool(tool: str) -> None:
    st.session_state["basic_tools_active_v2137"] = tool


def _send_to_ai(article: GuideArticle) -> None:
    payload = articles_json((article,))
    st.session_state["ai_review_handoff_content_v2143"] = payload
    st.session_state["ai_review_content_v2143"] = payload
    st.session_state["workflow_tabs"] = "AI Review"
    st.session_state["cloneone_surface_v2137"] = "cloning"


def _render_list(heading: str, values: tuple[str, ...]) -> None:
    st.markdown(f"#### {heading}")
    st.markdown("\n".join(f"- {value}" for value in values))


def _render_article(article: GuideArticle, *, key_prefix: str) -> None:
    with st.container(border=True):
        st.markdown(f"### {article.title}")
        st.caption(f"{article.category} · article {article.article_id} · version {article.version}")
        st.write(article.summary)
        st.markdown(f"**Principle:** {article.principle}")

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
        st.markdown("#### Source evidence")
        for reference in article.references:
            st.markdown(f"[{reference.citation}]({reference.url})")
            st.caption(f"Supports: {reference.supports} · {reference.source_role}")

        st.markdown("#### Compatible validated tools")
        if article.compatible_tools:
            columns = st.columns(min(3, len(article.compatible_tools)))
            for index, tool in enumerate(article.compatible_tools):
                columns[index % len(columns)].button(
                    f"Open {tool}",
                    width="stretch",
                    key=f"{key_prefix}_handoff_{article.article_id}_{index}_v2145",
                    on_click=_send_to_tool,
                    args=(tool,),
                    help="Opens the validated tool. Guide content is not converted into an automatic design.",
                )
        else:
            st.info("No compatible design hand-off is enabled for this article.")
        st.button(
            "Preview this article in AI Review",
            width="stretch",
            key=f"{key_prefix}_ai_{article.article_id}_v2145",
            on_click=_send_to_ai,
            args=(article,),
            help="Transfers source-linked text within this browser session. No provider is contacted.",
        )


def _comparison_rows(articles: tuple[GuideArticle, ...]) -> list[dict[str, str]]:
    field_names: list[str] = []
    for article in articles:
        for name, _ in article.facts:
            if name not in field_names:
                field_names.append(name)
    rows = []
    for field in field_names:
        row = {"Criterion": field}
        for article in articles:
            row[article.title] = article.fact_map.get(field, "Not applicable")
        rows.append(row)
    return rows


def render_scientific_guide(guide_type: str) -> None:
    key_prefix = f"{GUIDE_STATE_PREFIX}{_slug(guide_type)}"
    heading, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    heading.subheader(guide_type)
    reset.button(
        "Reset guide",
        width="stretch",
        key=f"{key_prefix}_reset_v2145",
        on_click=_reset,
        args=(guide_type,),
    )
    descriptions = {
        CLONING: "Compare established cloning families, junction constraints and validation needs without automatic method selection.",
        INTEGRATION: "Review organism-aware genome-integration approaches, failure modes and validation requirements for research planning.",
        CRISPR: "Compare DNA- and RNA-targeting CRISPR systems without treating guide nomination as proof of activity, specificity or safety.",
    }
    st.write(descriptions[guide_type])
    st.info(
        "Educational and planning reference only. Choose methods manually, consult the cited sources and "
        "use an organism- and institution-approved protocol before experimental work."
    )
    manifest = guide_catalog_manifest()
    metrics = st.columns(4)
    metrics[0].metric("Catalog release", GUIDE_CATALOG_RELEASE)
    metrics[1].metric("Articles", manifest["guide_counts"][guide_type])
    metrics[2].metric("Sources", manifest["reference_count"])
    metrics[3].metric("Review", "Pending independent review")
    st.caption(GUIDE_CATALOG_REVIEW_STATUS)

    all_articles = search_guides(guide_type=guide_type)
    categories = tuple(sorted({article.category for article in all_articles}))
    with st.container(border=True):
        st.markdown("### Find and compare")
        search_column, category_column = st.columns([2, 1])
        query = search_column.text_input(
            "Search methods, organisms, constraints or evidence",
            key=f"{key_prefix}_query_v2145",
        )
        category = category_column.selectbox(
            "Category",
            ("All categories",) + categories,
            key=f"{key_prefix}_category_v2145",
        )
        articles = search_guides(
            query,
            guide_type=guide_type,
            category=None if category == "All categories" else category,
        )
        st.caption(f"{len(articles)} matching article(s). Results are alphabetical, not ranked recommendations.")

    if not articles:
        st.info("No guide article matches these manual filters.")
        return

    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Article": article.title,
                    "Category": article.category,
                    "Summary": article.summary,
                    "Tool hand-offs": ", ".join(article.compatible_tools) or "None",
                }
                for article in articles
            ]
        ),
        width="stretch",
        hide_index=True,
    )

    labels = {article.title: article for article in articles}
    selected_title = st.selectbox(
        "Article details",
        tuple(labels),
        key=f"{key_prefix}_article_v2145",
    )
    selected = labels[selected_title]
    _render_article(selected, key_prefix=key_prefix)

    st.markdown("### Manual side-by-side comparison")
    compare_titles = st.multiselect(
        "Select up to three articles; CloneOne does not choose a preferred method",
        tuple(labels),
        max_selections=3,
        key=f"{key_prefix}_compare_v2145",
    )
    compared = tuple(labels[title] for title in compare_titles)
    if compared:
        st.dataframe(pd.DataFrame(_comparison_rows(compared)), width="stretch", hide_index=True)

    st.markdown("### Auditable downloads")
    export_scope = compared or (selected,)
    export_name = f"cloneone_{_slug(guide_type)}_{GUIDE_CATALOG_RELEASE}"
    download_columns = st.columns(3)
    download_columns[0].download_button(
        "Download JSON",
        articles_json(export_scope),
        file_name=f"{export_name}.json",
        mime="application/json",
        width="stretch",
        key=f"{key_prefix}_json_v2145",
    )
    download_columns[1].download_button(
        "Download CSV",
        articles_csv(export_scope),
        file_name=f"{export_name}.csv",
        mime="text/csv",
        width="stretch",
        key=f"{key_prefix}_csv_v2145",
    )
    download_columns[2].download_button(
        "Download Markdown",
        articles_markdown(export_scope),
        file_name=f"{export_name}.md",
        mime="text/markdown",
        width="stretch",
        key=f"{key_prefix}_markdown_v2145",
    )
    with st.expander("Catalog governance and release status", expanded=False):
        st.markdown(
            "- The bundled guide catalog is immutable application reference data; searches and selections are not stored.\n"
            "- Primary sources establish mechanisms or demonstrations, not universal performance guarantees.\n"
            "- Method comparison is user-controlled and alphabetical; no AI ranks or selects a strategy.\n"
            "- Tool hand-offs open only already validated CloneOne tools and do not auto-fill an experimental design.\n"
            "- Cas13 articles are educational only because CloneOne does not implement RNA-guide design.\n"
            "- Independent qualified scientific review remains a public-release gate."
        )
        st.json(manifest)


def render_cloning_strategy_guide() -> None:
    render_scientific_guide(CLONING)


def render_genome_integration_guide() -> None:
    render_scientific_guide(INTEGRATION)


def render_crispr_system_guide() -> None:
    render_scientific_guide(CRISPR)
