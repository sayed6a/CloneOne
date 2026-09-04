from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.public_tools import canonical_basic_tool_label, public_tool_by_id
from cloneone.services.export_branding import safe_export_stem
from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]
ILLUSTRATE_LABEL = "Illustrate Plasmid/Vector/Multiple CDS"
DESIGN_LABEL = "Design and Generate Plasmid/Vector"


def _tools_page() -> AppTest:
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    return app.button(key="showcase_top_tools_v2137").click().run(timeout=30)


def test_plasmid_tool_names_are_canonical_and_old_sessions_are_migrated():
    assert public_tool_by_id("plasmid_map").display_name == ILLUSTRATE_LABEL
    assert public_tool_by_id("plasmid_design").display_name == DESIGN_LABEL
    assert canonical_basic_tool_label("Plasmid Mapper") == ILLUSTRATE_LABEL
    assert canonical_basic_tool_label("Design Plasmid") == DESIGN_LABEL


def test_safe_export_stem_removes_path_characters():
    assert safe_export_stem("  My plasmid/vector: 7  ") == "My_plasmid_vector__7"
    assert safe_export_stem("../../") == "CloneOne_output"


def test_illustration_name_defaults_from_input_and_updates_the_map_title():
    app = _tools_page()
    app.button(key=f"showcase_basic_{_stable_key(ILLUSTRATE_LABEL)}_v2160").click().run(
        timeout=30
    )
    app.text_input(key="plasmid_mapper_v2141_paste_name").set_value("pInput")
    app.text_area(key="plasmid_mapper_v2141_paste_text").set_value("ATGC" * 80)
    app.button(key="plasmid_mapper_v2141_load_paste").click().run(timeout=30)

    assert not app.exception
    name_input = app.text_input(key="plasmid_mapper_output_name_v2185")
    assert name_input.value == "pInput"

    name_input.set_value("Renamed vector illustration").run(timeout=30)

    assert not app.exception
    assert any(
        "Renamed vector illustration" in str(markdown.value)
        for markdown in app.markdown
    )


def test_design_output_name_defaults_from_the_selected_backbone():
    app = _tools_page()
    app.button(key=f"showcase_basic_{_stable_key(DESIGN_LABEL)}_v2160").click().run(timeout=30)
    app.text_input(key="design_plasmid_backbone_v2143_paste_name").set_value("pBackbone")
    app.text_area(key="design_plasmid_backbone_v2143_paste_text").set_value("ATGC" * 120)
    app.button(key="design_plasmid_backbone_v2143_load_paste").click().run(timeout=30)

    assert not app.exception
    name_input = app.text_input(key="design_plasmid_name_v2143")
    assert name_input.label == "Design and output file name (optional)"
    assert name_input.value == "pBackbone_design"
