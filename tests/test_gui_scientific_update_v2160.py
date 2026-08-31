from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.services.parts_catalog import PART_CATEGORIES, catalog_manifest
from cloneone.services.plasmid_design import (
    assemble_plasmid,
    custom_component,
    reference_vector_document,
)
from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]
APPLICATION = ROOT / "cloneone" / "ui" / "application.py"


def _tools_page() -> AppTest:
    app = AppTest.from_file(str(APPLICATION)).run(timeout=30)
    return app.button(key="showcase_top_tools_v2137").click().run(timeout=30)


def test_home_explore_pages_are_informational_and_have_no_launch_actions():
    app = AppTest.from_file(str(APPLICATION)).run(timeout=30)
    app.button(key="home_card_cloning_v2160").click().run(timeout=30)
    assert not app.exception
    assert any(item.value == "## Cloning Tools guide" for item in app.markdown)
    labels = [button.label for button in app.button]
    assert "Start Cloning Workflow" not in labels
    assert not any(label.startswith("Open ") for label in labels)

    app.button(key="home_detail_back_v2160").click().run(timeout=30)
    app.button(key="home_card_basic_v2160").click().run(timeout=30)
    assert not app.exception
    assert any(item.value == "## Basic Tools guide" for item in app.markdown)
    assert not any(button.label.startswith("Open ") for button in app.button)


def test_tools_page_lists_each_workspace_and_tool_once_without_generic_open_buttons():
    app = _tools_page()
    labels = [button.label for button in app.button]
    assert "Open Tools" not in labels
    assert "Open Basic Tools" not in labels
    assert "Open Cloning Tools" not in labels
    assert labels.count("ORF Finder") == 1
    assert labels.count("GOI Optimization Tool") == 1
    assert labels.count("Find Restriction Sites & Map") == 1
    assert "Vectors & Biological Parts Database" not in labels


def test_resources_contains_tutorial_but_no_cloneone_download_or_install_surface():
    app = AppTest.from_file(str(APPLICATION)).run(timeout=30)
    app.button(key="showcase_top_resources_v2137").click().run(timeout=30)
    assert not app.exception
    rendered = " ".join(item.value for item in app.markdown)
    assert "## Tutorial" in rendered
    assert "## Downloads" not in rendered
    assert "How to install" not in rendered
    assert "Open download" not in [button.label for button in app.button]
    assert [button.label for button in app.button].count("Open Vectors & Biological Parts Database") == 1


def test_parts_catalog_has_explicit_reference_categories_and_database_has_no_download():
    assert {
        "purification tag",
        "solubility fusion",
        "protein linker",
        "DNA spacer",
        "localization signal",
        "recombination site",
        "CRISPR component",
    } <= set(PART_CATEGORIES)
    assert catalog_manifest()["record_count"] >= 23

    app = AppTest.from_file(str(APPLICATION)).run(timeout=30)
    app.button(key="showcase_top_resources_v2137").click().run(timeout=30)
    app.button(
        key=f"showcase_resource_{_stable_key('Vectors & Biological Parts Database')}_v2162"
    ).click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == "Vectors & Biological Parts Database"
    assert not app.get("download_button")
    visible = " ".join(item.value for item in (*app.info, *app.caption, *app.markdown))
    assert "never accepts" in visible


def test_plasmid_design_context_blocks_incompatible_t7_and_nonunique_mcs():
    backbone = reference_vector_document("J01749.1")
    parts = [
        custom_component(
            name="test MCS",
            category="MCS/assembly",
            sequence="GAATTCGAATTC",
            hosts=("Bacterium",),
        )
    ]
    design = assemble_plasmid(
        backbone,
        design_name="blocked_context",
        host="Bacterium",
        vector_type="Plasmid",
        insertion_position=backbone.length,
        components=parts,
        topology="linear",
        design_context={
            "assembly_method": "Restriction / MCS",
            "cargo_mode": "Multiple cloning site",
            "mcs_enzymes": ["EcoRI"],
            "promoter_system": "T7",
            "t7_rna_polymerase_available": False,
        },
    )
    codes = {issue.code for issue in design.issues}
    assert "t7-system-incomplete" in codes
    assert "mcs-site-not-unique" in codes
    assert design.document.topology == "linear"
    assert design.envelope.settings["design_context"]["assembly_method"] == "Restriction / MCS"


def test_design_plasmid_exposes_guided_and_manual_modes_and_host_roles():
    app = _tools_page()
    app.button(key=f"showcase_basic_{_stable_key('Design Plasmid')}_v2160").click().run(timeout=30)
    assert not app.exception
    assert app.radio(key="design_plasmid_mode_v2160").options == [
        "Guided default",
        "Manual assembly",
    ]
    labels = {selectbox.label for selectbox in app.selectbox}
    assert {"Design purpose", "Propagation host", "Expression/final host", "Final topology"} <= labels
    assert any(selectbox.label == "Assembly method" for selectbox in app.selectbox)
