import random
from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.learning import COURSE_TRACKS
from cloneone.legacy.final_review_tools import construct_from_record

# These three moved into the shared service so CloneOne for Mac's primer
# stage produces the same files as the page.
from cloneone.services.primer_design import (
    amplicon_fasta,
    construct_document,
    design_detection_primers,
    primer_report_markdown,
    validate_target_region,
)

ROOT = Path(__file__).resolve().parents[1]


def _source(relative: str) -> str:
    return (ROOT / relative).read_text(encoding="utf-8")


def test_home_is_information_tutorial_and_downloads_without_section_cards():
    source = _source("cloneone/ui/showcase.py")
    home = source[source.index("def _render_home"):source.index("def _render_resources")]
    assert home.index("_render_tutorial()") < home.index("_render_downloads()")
    assert "HOME_SECTIONS" not in source
    assert "home_card_" not in source
    assert "showcase_home_section_v2137" not in source
    assert 'DOWNLOAD_PLATFORMS = ("macOS", "Windows", "Linux")' in source


def test_learning_catalog_has_every_approved_track_and_safe_structure():
    assert len(COURSE_TRACKS) == 19
    titles = " ".join(course.title for course in COURSE_TRACKS).casefold()
    for expected in (
        "sequence retrieval",
        "primer-design",
        "pcr",
        "gel electrophoresis",
        "reverse transcription",
        "qpcr",
        "construct",
        "expression-cassette",
        "cloning strategy",
        "competent cells",
        "heat-shock",
        "protein expression",
        "protein extraction",
        "affinity purification",
        "quantification",
        "knockout",
        "crispr",
        "sanger",
        "alignment",
    ):
        assert expected in titles
    for course in COURSE_TRACKS:
        assert course.objectives and course.selection_guidance and course.common_problems
        assert course.interpretation and course.safety and course.related_tools
        assert course.references
        assert all(reference.url.startswith("https://") for reference in course.references)


def test_resources_and_support_are_continuous_pages_without_section_tabs():
    source = _source("cloneone/ui/showcase.py")
    resources = source[source.index("def _render_resources"):source.index("def _render_contact")]
    assert "_render_tutorial()" in resources
    assert "_render_downloads()" not in resources
    assert "How to install" not in resources
    assert "_section_nav" not in resources
    support = source[source.index("def _render_support"):source.index("def render_showcase")]
    assert support.index("_render_contact()") < support.index("_render_faq()") < support.index("_render_legal()")
    assert "_section_nav" not in support


def test_resources_and_support_render_all_sections_together():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_resources_v2137").click().run(timeout=30)
    assert not app.exception
    visible = [item.value for item in app.markdown]
    assert "## Tutorial" in visible
    assert "## Scientific Guides" in visible
    assert "## Downloads" not in visible
    app.button(key="showcase_top_support_v2137").click().run(timeout=30)
    assert not app.exception
    visible = [item.value for item in app.markdown]
    assert "## Contact & Support" in visible
    assert "## FAQ" in visible
    assert "## Legal & Privacy" in visible


def test_unified_tools_route_and_cloning_workflow_order():
    application = _source("cloneone/ui/application.py")
    workbench = _source("cloneone/ui/workbench.py")
    assert 'cloneone_surface_v2137"] = "tools"' in _source("cloneone/ui/showcase.py")
    assert 'workspace = st.session_state.get("cloneone_tools_workspace_v2150"' in application
    workflow = workbench[workbench.index("WORKFLOW_TABS="):workbench.index("# Mouse-first interaction styling")]
    assert workflow.index("TAB_EXPRESSION") < workflow.index("TAB_RNA_EXPRESSION")
    assert workflow.index("TAB_RNA_EXPRESSION") < workflow.index("TAB_INPUTS")
    assert workflow.index("TAB_INPUTS") < workflow.index("TAB_CONSTRUCT")
    assert workflow.index("TAB_CONSTRUCT") < workflow.index("TAB_PRIMERS")
    assert workflow.index("TAB_PRIMERS") < workflow.index("TAB_AI_REVIEW")
    assert workflow.index("TAB_AI_REVIEW") < workflow.index("TAB_VERIFICATION")
    assert 'TAB_CONSTRUCT="Final Construct Validation"' in workbench
    assert 'TAB_VERIFICATION="Sequenced Construct Validation"' in workbench


def test_transferred_construct_hides_direct_input_until_reset():
    sequence = "ATG" + "GCT" * 100 + "TAA"
    construct = construct_from_record(
        {"name": "demo", "sequence": sequence, "topology": "circular", "features": []}
    )
    construct.metadata["review_source"] = "newly_cloned_ligated_vector"
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "workbench.py"))
    app.session_state["workflow_tabs"] = "Final Construct Validation"
    app.session_state["review_incoming_construct_v292"] = construct
    app.session_state["review_construct_v29"] = construct
    app.session_state["review_circular_v29"] = True
    app.session_state["review_construct_name_v2150"] = "Final cloned construct"
    app.run(timeout=30)
    assert not app.exception
    assert not any(button.label == "Upload your sequence file" for button in app.button)
    assert any(field.label == "Construct name" for field in app.text_input)
    app.button(key="reset_final_review_v29").click().run(timeout=30)
    assert not app.exception
    assert any(button.label == "Upload your sequence file" for button in app.button)


def test_suggested_primers_reuses_shared_service_and_builds_complete_exports():
    generator = random.Random(2150)
    sequence = "".join(generator.choice("ACGT") for _ in range(600))
    construct = construct_from_record(
        {
            "name": "final_demo",
            "sequence": sequence,
            "topology": "circular",
            "features": [{"type": "CDS", "start": 100, "end": 500, "strand": 1, "label": "GOI"}],
        }
    )
    document = construct_document(
        construct,
        name="Final cloned construct",
        topology="circular",
        cloning_method="Gibson Assembly",
    )
    region = validate_target_region(document, 101, 500)
    envelope = design_detection_primers(document, region)
    assert len(envelope.results["primers"]) == 2
    amplicons = amplicon_fasta(envelope)
    assert ">DET_amplicon" in amplicons
    assert envelope.results["amplicons"][0]["sequence"] in amplicons
    report = primer_report_markdown(envelope, document, cloning_method="Gibson Assembly")
    for required in (
        "Complete sequence 5′→3′",
        "Annealing sequence 5′→3′",
        "Binding coordinates",
        "Hairpin / homodimer / heterodimer Tm",
        "Amplicon",
        "Methods and limitations",
    ):
        assert required in report
    ui_source = _source("cloneone/ui/suggested_cloning_primers.py")
    for download in (
        "Download primer table as CSV",
        "Download primers as FASTA",
        "Download amplicons as FASTA",
        "Download final construct as FASTA",
        "Download annotated construct as GenBank",
        "Download design audit as JSON",
        "Download primer design workbook as XLSX",
        "Download map as SVG",
        "Download map as PNG",
        "Download full report as Markdown",
    ):
        assert download in ui_source


def test_suggested_primer_page_runs_and_exposes_all_downloads():
    generator = random.Random(2150)
    sequence = "".join(generator.choice("ACGT") for _ in range(600))
    construct = construct_from_record(
        {
            "name": "final_demo",
            "sequence": sequence,
            "topology": "circular",
            "features": [{"type": "CDS", "start": 100, "end": 500, "strand": 1, "label": "GOI"}],
        }
    )
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "workbench.py"))
    app.session_state["workflow_tabs"] = "Suggested Cloning Primers"
    app.session_state["review_construct_v29"] = construct
    app.session_state["review_construct_name_v2150"] = "Final cloned construct"
    app.session_state["review_circular_v29"] = True
    app.run(timeout=30)
    app.number_input(key="suggested_primers_target_start_v2150").set_value(101).run(timeout=30)
    app.number_input(key="suggested_primers_target_end_v2150").set_value(500).run(timeout=30)
    app.button(key="suggested_primers_run_v2150").click().run(timeout=30)
    assert not app.exception
    assert [download.label for download in app.get("download_button")][-11:] == [
        "Download primer table as CSV",
        "Download primers as FASTA",
        "Download amplicons as FASTA",
        "Download final construct as FASTA",
        "Download annotated construct as GenBank",
        "Download design audit as JSON",
        "Download primer design workbook as XLSX",
        "Download map as SVG",
        "Download map as PNG",
        "Download full report as Markdown",
        "Download provenance record (JSON)",
    ]


def test_back_navigation_and_project_storage_match_public_model():
    combined = _source("cloneone/ui/basic_tools.py") + _source("cloneone/ui/workbench.py")
    assert "Back to showcase" not in combined
    assert '"Back to Tools"' in combined
    workflow = _source("cloneone/ui/workbench.py")
    navigation = workflow[workflow.index("def _workflow_nav"):workflow.index("def _section_nav")]
    assert "Project Directory" not in navigation
    assert "TAB_PROJECTS" not in workflow
