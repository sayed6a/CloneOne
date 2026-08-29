import csv
import io
import json
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone.services.scientific_guides import (
    CLONING,
    CRISPR,
    GUIDE_CATALOG_RELEASE,
    GUIDE_CATALOG_REVIEW_STATUS,
    INTEGRATION,
    articles_csv,
    articles_json,
    articles_markdown,
    get_guide,
    guide_articles,
    guide_catalog_manifest,
    search_guides,
)
from cloneone.ui.basic_tools import IMPLEMENTED_TOOLS, _tool_key

ROOT = Path(__file__).resolve().parents[1]


def test_stage9_catalog_is_versioned_complete_and_pending_independent_review():
    manifest = guide_catalog_manifest()
    assert manifest["catalog_release"] == GUIDE_CATALOG_RELEASE == "2026.08.29-r1"
    assert manifest["review_status"] == GUIDE_CATALOG_REVIEW_STATUS
    assert "pending independent scientific review" in GUIDE_CATALOG_REVIEW_STATUS
    assert manifest["guide_counts"] == {CLONING: 13, INTEGRATION: 10, CRISPR: 6}
    assert manifest["article_count"] == 29
    assert manifest["reference_count"] >= 30
    assert "no user search or selection storage" in manifest["persistence"]
    assert len({article.article_id for article in guide_articles()}) == 29


@pytest.mark.parametrize(
    ("guide_type", "required_facts"),
    (
        (CLONING, {"Insert number/size", "Sequence constraints", "Scar outcome"}),
        (
            INTEGRATION,
            {"Suitable organisms", "Selection/counterselection", "Homology requirements", "Common failure points"},
        ),
        (
            CRISPR,
            {
                "Class/type",
                "Effector",
                "Target molecule",
                "PAM/PFS",
                "Guide architecture",
                "Targeting mechanism",
                "Cleavage pattern",
                "Off-target considerations",
            },
        ),
    ),
)
def test_every_article_has_required_structure_evidence_and_validation(guide_type, required_facts):
    for article in guide_articles(guide_type):
        assert required_facts <= set(article.fact_map)
        assert article.summary and article.principle
        assert article.components and article.workflow and article.use_cases
        assert article.advantages and article.limitations and article.validation
        assert article.references
        assert all(reference.url.startswith("https://") for reference in article.references)
        assert all(reference.supports for reference in article.references)
        assert any(
            label in article.warning.casefold()
            for label in ("validation", "educational", "planning")
        )


def test_cloning_and_integration_scope_contains_required_families_and_organisms():
    cloning_text = " ".join(article.title for article in guide_articles(CLONING)).casefold()
    for expected in (
        "restriction",
        "ta cloning",
        "blunt",
        "gibson",
        "golden gate",
        "gateway",
        "in-fusion",
        "ligation-independent",
        "topo",
        "yeast",
        "recombineering",
        "crispr-assisted",
    ):
        assert expected in cloning_text
    integration_categories = {article.category for article in guide_articles(INTEGRATION)}
    assert {"Bacteria", "Yeast", "Mammalian cell lines", "Plants", "Bacteriophages", "Eukaryotic viral vectors"} <= integration_categories
    assert any("insect" in article.summary.casefold() or "insect" in article.category.casefold() for article in guide_articles(INTEGRATION))


def test_crispr_catalog_distinguishes_supported_dna_handoffs_from_educational_cas13():
    spcas9 = get_guide("crispr-spcas9")
    cas12a = get_guide("crispr-as-lb-cas12a")
    assert spcas9.compatible_tools == ("CRISPR-Cas Guide RNA and PAM Finder",)
    assert cas12a.compatible_tools == ("CRISPR-Cas Guide RNA and PAM Finder",)
    for article_id in ("crispr-cas13a", "crispr-cas13b", "crispr-cas13d"):
        article = get_guide(article_id)
        assert article.compatible_tools == ()
        assert "does not implement Cas13 guide design" in article.warning
        assert article.fact_map["Target molecule"] == "Single-stranded RNA"
    all_sources = {reference.source_id for article in guide_articles(CRISPR) for reference in article.references}
    assert "doi:10.1038/s41564-025-02180-8" in all_sources


def test_search_is_manual_deterministic_and_exports_are_auditable():
    matches = search_guides("seamless overlap", guide_type=CLONING)
    assert {article.article_id for article in matches} >= {"cloning-gibson", "cloning-in-fusion"}
    assert [article.title for article in matches] == sorted(article.title for article in matches)
    selected = (get_guide("cloning-gibson"), get_guide("cloning-golden-gate"))
    payload = json.loads(articles_json(selected))
    assert payload["manifest"]["review_status"] == GUIDE_CATALOG_REVIEW_STATUS
    assert [article["article_id"] for article in payload["articles"]] == [article.article_id for article in selected]
    rows = list(csv.DictReader(io.StringIO(articles_csv(selected))))
    assert len(rows) == 2
    assert rows[0]["review_status"] == GUIDE_CATALOG_REVIEW_STATUS
    markdown = articles_markdown(selected)
    assert "# CloneOne Scientific Guides" in markdown
    assert "Gibson et al." in markdown
    assert "pending independent scientific review" in markdown


def test_invalid_guide_type_and_unknown_article_are_rejected():
    with pytest.raises(ValueError, match="Unknown guide type"):
        guide_articles("Unknown")
    with pytest.raises(KeyError):
        get_guide("not-an-article")


def _open_guide(label: str):
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key="showcase_open_basic_v2137").click().run(timeout=30)
    return app.button(key=f"basic_tool_nav_{_tool_key(label)}_v2137").click().run(timeout=30)


@pytest.mark.parametrize("label", (CLONING, INTEGRATION, CRISPR))
def test_each_scientific_guide_is_active_public_memory_only_and_exportable(label):
    assert label in IMPLEMENTED_TOOLS
    app = _open_guide(label)
    assert not app.exception
    assert app.subheader[0].value == label
    assert any(metric.label == "Catalog release" and metric.value == GUIDE_CATALOG_RELEASE for metric in app.metric)
    assert [button.label for button in app.get("download_button")] == [
        "Download JSON",
        "Download CSV",
        "Download Markdown",
    ]
    assert not any("login" in button.label.casefold() for button in app.button)
    assert not any("save" in button.label.casefold() and "project" in button.label.casefold() for button in app.button)
    visible = " ".join(item.value for kind in (app.info, app.warning, app.caption) for item in kind)
    assert "Educational" in visible
    assert "pending independent scientific review" in visible


def test_crispr_system_ui_exposes_finder_only_for_implemented_dna_systems():
    app = _open_guide(CRISPR)
    selector = app.selectbox(key="scientific_guide_crispr_system_article_v2145")
    selector.select("Streptococcus pyogenes Cas9 (SpCas9)").run(timeout=30)
    assert any(button.label == "Open CRISPR-Cas Guide RNA and PAM Finder" for button in app.button)
    selector = app.selectbox(key="scientific_guide_crispr_system_article_v2145")
    selector.select("Cas13a").run(timeout=30)
    assert not app.exception
    assert not any(button.label == "Open CRISPR-Cas Guide RNA and PAM Finder" for button in app.button)
    assert any("does not implement Cas13 guide design" in warning.value for warning in app.warning)


def test_guide_tool_handoff_opens_validated_tool_without_persisting_a_design():
    app = _open_guide(CLONING)
    selector = app.selectbox(key="scientific_guide_cloning_article_v2145")
    selector.select("Gibson assembly").run(timeout=30)
    app.button(key="scientific_guide_cloning_handoff_cloning-gibson_0_v2145").click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == "Design Primers"
    assert not any("Save to project" in button.label for button in app.button)
