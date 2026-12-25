import json
import logging
from dataclasses import asdict
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone.analytics import PUBLIC_EVENT_MARKER, record_public_tool_event
from cloneone.cli import main as cloneone_cli
from cloneone.legacy.expression_architecture import design_expression_construct
from cloneone.legacy.expression_tools import (
    PREFERRED,
    buffer_guidance,
    expression_assessment,
    optimize_cds,
    optimize_disfavored_cds,
)
from cloneone.public_tools import (
    HANDLER_IMPORTS,
    public_tool_by_id,
    public_tool_by_slug,
    public_tools,
    resolve_public_tool_handler,
)
from cloneone.services.expression import ExpressionDesignRequest, run_expression_design
from cloneone.web_metadata import public_web_manifest

ROOT = Path(__file__).resolve().parents[1]
DIRECT_APP = ROOT / "tests" / "direct_route_app.py"

EXPECTED_SLUGS = {
    "codon-optimization",
    "orf-finder",
    "dna-translation",
    "reverse-complement",
    "protein-analysis",
    "primer-design",
    "restriction-sites",
    "plasmid-map",
    "plasmid-design",
    "crispr-guide-finder",
    "eukaryotic-sequence-analysis",
    "protein-targeting",
    "eukaryotic-cassette-validator",
    "rna-expression-cloning",
    "rna-final-construct-validation",
}


def test_authoritative_registry_has_fifteen_unique_top_level_routes_and_safe_handlers():
    tools = public_tools()
    assert len(tools) == 15
    assert {tool.slug for tool in tools} == EXPECTED_SLUGS
    assert len({tool.tool_id for tool in tools}) == 15
    assert all("/" not in tool.slug for tool in tools)
    assert all(tool.handler_id in HANDLER_IMPORTS for tool in tools)
    assert all(tool.page_title.endswith("| CloneOne") for tool in tools)
    assert all(tool.input_summary and tool.output_summary for tool in tools)
    assert all(set(tool.related_tool_ids) <= {item.tool_id for item in tools} for tool in tools)
    assert public_tool_by_slug("orf-finder").tool_id == "orf_finder"
    assert public_tool_by_id("protein_analysis").slug == "protein-analysis"


def test_every_registry_handler_resolves_through_the_fixed_allowlist():
    for tool in public_tools():
        assert callable(resolve_public_tool_handler(tool.handler_id))
    goi_source = (ROOT / "cloneone" / "ui" / "goi_optimization.py").read_text(encoding="utf-8")
    assert "workbench.py" in goi_source
    assert "optimize_cds" not in goi_source
    workbench = (ROOT / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert "run_expression_design(ExpressionDesignRequest(" in workbench


def test_streamlit_entrypoint_registers_hidden_stable_routes_without_iframe_relaxation():
    source = (ROOT / "cloneone" / "ui" / "application.py").read_text(encoding="utf-8")
    config = (ROOT / ".streamlit" / "config.toml").read_text(encoding="utf-8")
    assert "st.Page(" in source
    assert "basic_tools_page" in source
    assert "st.navigation(" in source
    assert 'position="hidden"' in source
    assert "url_path=tool.slug" in source
    assert "xsrfCookieSameSite" not in config
    assert "corsAllowedOrigins" not in config


def test_web_manifest_keeps_canonical_and_application_hosts_centralized():
    environment = {
        "CLONEONE_PUBLIC_SITE_BASE_URL": "https://www.cloneone.de/",
        "CLONEONE_PUBLIC_APP_BASE_URL": "https://app.cloneone.de/",
    }
    manifest = public_web_manifest(environment)
    assert len(manifest) == 15
    orf = next(item for item in manifest if item["id"] == "orf_finder")
    assert orf["canonical_url"] == "https://www.cloneone.de/tools/orf-finder"
    assert orf["application_url"] == "https://app.cloneone.de/orf-finder"
    assert orf["json_ld"]["isAccessibleForFree"] is True
    assert orf["json_ld"]["@type"] == "SoftwareApplication"


def test_cli_exports_the_same_fifteen_record_web_manifest(capsys, monkeypatch):
    monkeypatch.setenv("CLONEONE_PUBLIC_SITE_BASE_URL", "https://cloneone.de")
    monkeypatch.setenv("CLONEONE_PUBLIC_APP_BASE_URL", "https://cloneone.streamlit.app")
    cloneone_cli(["--web-manifest"])
    manifest = json.loads(capsys.readouterr().out)
    assert {item["slug"] for item in manifest} == EXPECTED_SLUGS


def test_public_route_analytics_are_disabled_by_default_and_content_free(caplog):
    state = {}
    assert (
        record_public_tool_event(
            "direct_tool_view",
            tool_id="orf_finder",
            state=state,
            environment={},
        )
        is False
    )
    assert not caplog.text
    with caplog.at_level(logging.INFO, logger="cloneone.analytics"):
        assert (
            record_public_tool_event(
                "direct_tool_view",
                tool_id="orf_finder",
                state=state,
                environment={"CLONEONE_PUBLIC_ANALYTICS_ENABLED": "true"},
            )
            is True
        )
        assert (
            record_public_tool_event(
                "direct_tool_view",
                tool_id="orf_finder",
                state=state,
                environment={"CLONEONE_PUBLIC_ANALYTICS_ENABLED": "true"},
            )
            is False
        )
    line = next(line for line in caplog.messages if line.startswith(PUBLIC_EVENT_MARKER))
    payload = json.loads(line.removeprefix(PUBLIC_EVENT_MARKER))
    assert set(payload) == {"event", "tool_id", "version"}
    assert payload["tool_id"] == "orf_finder"
    with pytest.raises((KeyError, ValueError)):
        record_public_tool_event(
            "direct_tool_view",
            tool_id="user supplied sequence",
            state={},
            environment={"CLONEONE_PUBLIC_ANALYTICS_ENABLED": "true"},
        )


@pytest.mark.parametrize(
    ("slug", "expected_heading"),
    (
        ("orf-finder", "ORF Finder"),
        ("protein-analysis", "Protein Sequence Analysis"),
        ("codon-optimization", "GOI Optimization Tool"),
        ("eukaryotic-sequence-analysis", "Eukaryotic CDS & Transcript Analysis"),
    ),
)
def test_representative_direct_routes_open_without_home_or_ui_exception(slug, expected_heading):
    app = AppTest.from_file(str(DIRECT_APP))
    app.session_state["direct_route_slug_v2180"] = slug
    app.run(timeout=30)
    assert not app.exception
    visible = " ".join(
        str(item.value) for item in (*app.title, *app.header, *app.subheader, *app.markdown)
    )
    assert expected_heading in visible
    assert any(link.label == "Back to Home" for link in app.get("page_link"))
    assert any(link.label == "All Basic Tools" for link in app.get("page_link"))


def test_registry_file_contains_public_metadata_only():
    registry = (ROOT / "cloneone" / "data" / "public_tools.json").read_text(encoding="utf-8")
    forbidden = ("session_id", "filename", "sequence_data", "ip_address", "email_address")
    assert not any(value in registry for value in forbidden)


@pytest.mark.parametrize(
    "strategy",
    (
        "No codon changes",
        "Replace disfavored codons only",
        "Balanced optimization",
        "Strong optimization",
    ),
)
def test_shared_goi_service_matches_the_previous_low_level_orchestration_exactly(strategy):
    request = ExpressionDesignRequest(
        target_cds="ATGGAACTGGCTGCTGCTGCTGCTGCTTAA",
        donor_group="Bacterium",
        expression_host="E. coli BL21(DE3)",
        host_profile="E. coli BL21(DE3)",
        five_prime_enabled=True,
        codon_strategy=strategy,
        target_gc=(40, 65),
        avoid_sites=["EcoRI", "BamHI"],
    )
    shared = run_expression_design(request)

    preference = PREFERRED[request.host_profile]
    legacy_design = design_expression_construct(
        request.target_cds,
        request.donor_group,
        request.expression_host,
        preference,
        five_prime_enabled=request.five_prime_enabled,
        rare_codon_mode=request.codon_strategy,
        n_components=[],
        c_components=[],
        start_codon_action=request.start_codon_action,
        native_stop_action=request.native_stop_action,
        final_stop_codon=request.final_stop_codon,
    )
    preoptimization = legacy_design.preoptimization_cds
    low, high = request.target_gc
    if strategy == "No codon changes":
        legacy_optimization = optimize_cds(
            preoptimization,
            request.host_profile,
            target_gc_low=low,
            target_gc_high=high,
            avoid_sites=[],
            strength="Conservative",
        )
        legacy_optimization.optimized = preoptimization
        legacy_optimization.changed_codons = 0
        legacy_optimization.optimized_gc = legacy_optimization.original_gc
        legacy_optimization.optimized_preferred_fraction = (
            legacy_optimization.original_preferred_fraction
        )
        legacy_optimization.protein_unchanged = True
        legacy_optimization.changes = []
    elif strategy == "Replace disfavored codons only":
        legacy_optimization = optimize_disfavored_cds(
            preoptimization,
            request.host_profile,
            target_gc_low=low,
            target_gc_high=high,
            avoid_sites=request.avoid_sites,
            five_prime_codons=20,
        )
    else:
        legacy_optimization = optimize_cds(
            preoptimization,
            request.host_profile,
            target_gc_low=low,
            target_gc_high=high,
            avoid_sites=request.avoid_sites,
            strength="Aggressive" if strategy == "Strong optimization" else "Balanced",
        )
    legacy_assessment = expression_assessment(
        legacy_optimization.protein,
        request.host_profile,
    )
    legacy_buffers = buffer_guidance(
        legacy_assessment["properties"],
        legacy_assessment["tm_regions"],
        tag="None",
    )

    assert asdict(shared.design) == asdict(legacy_design)
    actual=asdict(shared.optimization)
    prior=asdict(legacy_optimization)
    assert actual.pop("warnings") == prior.pop("warnings") + [shared.assessment["recipient"]["explanation"]]
    assert actual == prior
    assert shared.assessment["recipient"]["name"] == request.expression_host
    assert not shared.preflight["blockers"]
    assert {k:shared.assessment[k] for k in legacy_assessment} == legacy_assessment
    assert shared.buffer_guidance == legacy_buffers


def test_standalone_protein_analysis_uses_shared_service_and_exposes_result_download():
    app = AppTest.from_file(str(DIRECT_APP))
    app.session_state["direct_route_slug_v2180"] = "protein-analysis"
    app.run(timeout=30)
    app.text_area(key="protein_analysis_v2180_paste_text").set_value("MKWVTFISLLFLFSSAYSR")
    app.button(key="protein_analysis_v2180_load_paste").click().run(timeout=30)
    assert app.button(key="run_protein_analysis_v2180").disabled is False
    app.button(key="run_protein_analysis_v2180").click().run(timeout=30)
    assert not app.exception
    result = app.session_state["protein_analysis_result_v2180"]
    assert result["status"] == "Calculated"
    assert result["protein_length_aa"] == 19
    assert [item.label for item in app.get("download_button")] == [
        # First, because it belongs to section 4 and describes that section's
        # numbers only -- not the whole-page PDF below it (M-09).
        "Download provenance record (JSON)",
        "Download expression regions and hosts as CSV",
        "Download complete expression analysis as JSON",
        "Download protein sequence analysis report as PDF"
    ]


def test_public_rna_final_page_accepts_direct_input_and_registers_shared_navigation():
    app=AppTest.from_file(str(DIRECT_APP))
    app.session_state['direct_route_slug_v2180']='rna-final-construct-validation'
    app.run(timeout=30)
    assert not app.exception
    assert set(app.session_state['rna_workflow_navigation_pages'])=={'cloning','final'}
    app.text_area(key='rna_final_paste').set_value('>direct_RNA\nGGTACGTAGCTGATCGTACG').run(timeout=30)
    app.button(key='rna_final_load').click().run(timeout=30)
    assert not app.exception
    assert app.session_state['review_construct_v29'].metadata['review_kind']=='rna'
    assert not app.tabs
