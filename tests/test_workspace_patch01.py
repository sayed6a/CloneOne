"""Exercise the purpose-based landing page against the real application router."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

APP = Path(__file__).resolve().parents[1] / "cloneone/ui/application.py"


def _app():
    return AppTest.from_file(APP, default_timeout=30).run()


def test_fresh_session_opens_workspace_and_labels_partial_workflows():
    app = _app()
    assert not app.exception
    assert app.session_state["showcase_top_nav_v2137"] == "Workspace"
    assert any(item.value == "# What do you want to build?" for item in app.markdown)
    assert len([button for button in app.button if button.key.startswith("workspace_start_")]) == 6
    captions = " ".join(item.value for item in app.caption)
    assert "Coordinated antibody-chain design and pairing checks are not available yet." in captions
    assert "Coordinated multigene assembly and expression checks are not available yet." in captions
    assert "does not generate or validate an edited allele" in captions
    assert not app.get("download_button")  # No invented project or scientific outputs.


@pytest.mark.parametrize("key, workspace, target", [
    ("workspace_start_clone", "cloning", "GOI Cloning Tool"),
    ("workspace_start_protein", "cloning", "GOI Optimization Tool"),
    ("workspace_start_rna", "cloning", "RNA Expression Cloning"),
    ("workspace_start_antibody", "basic", "Protein Sequence Analysis"),
    ("workspace_start_multigene", "basic", "Illustrate Plasmid/Vector/Multiple CDS"),
    ("workspace_figure_studio", "basic", "Illustrate Plasmid/Vector/Multiple CDS"),
    ("workspace_construct_review", "cloning", "Final Construct Validation"),
])
def test_workspace_opens_existing_scientific_tools(key, workspace, target):
    app = _app()
    app.button(key=key).click().run()
    assert not app.exception
    assert app.session_state["cloneone_surface_v2137"] == "tools"
    assert app.session_state["cloneone_tools_workspace_v2150"] == workspace
    state_key = "workflow_tabs" if workspace == "cloning" else "basic_tools_active_v2137"
    assert app.session_state[state_key] == target
    assert not any(item.value == "# What do you want to build?" for item in app.markdown)
    assert app.sidebar.button  # The real tool shell rendered, including its controls.


def test_genome_entry_opens_existing_guide_and_back_navigation():
    app = _app()
    app.button(key="workspace_start_genome").click().run()
    assert not app.exception
    assert app.session_state["showcase_top_nav_v2137"] == "Resources"
    assert app.session_state["showcase_resources_page_v2162"] == "Genome Integration Guide"
    assert any(item.value == "Genome Integration Guide" for item in app.subheader)
    app.button(key="showcase_top_workspace_v2137").click().run()
    assert not app.exception
    assert app.session_state["showcase_resources_page_v2162"] == "overview"
    assert any(item.value == "# What do you want to build?" for item in app.markdown)


def test_sequence_review_opens_complete_existing_tools_list():
    app = _app()
    app.button(key="workspace_sequence_review").click().run()
    assert not app.exception
    assert app.session_state["showcase_top_nav_v2137"] == "Tools"
    labels = [button.label for button in app.button]
    for label in ("ORF Finder", "Translate", "Protein Sequence Analysis", "Design Primers",
                  "RNA Expression Cloning", "Sequenced Construct Validation"):
        assert label in labels


def test_workspace_language_changes_keep_route_and_stable_button_identity():
    app = _app()
    identities = {button.key: button.proto.id for button in app.button}
    for language, heading, label in (
        ("de", "# Was möchten Sie erstellen?", "Abbildungsstudio öffnen"),
        ("zh", "# 您想构建什么？", "打开绘图工作室"),
        ("en", "# What do you want to build?", "Open Figure Studio"),
    ):
        app.selectbox(key="cloneone_language").set_value(language).run()
        assert not app.exception
        assert app.session_state["showcase_top_nav_v2137"] == "Workspace"
        assert any(item.value == heading for item in app.markdown)
        assert app.button(key="workspace_figure_studio").label == label
        assert identities == {button.key: button.proto.id for button in app.button}


def test_new_launch_uses_existing_reset_behavior_and_keeps_language():
    app = _app()
    app.selectbox(key="cloneone_language").set_value("de").run()
    app.session_state["previous_tool_result"] = {"sequence": "ATGAAATAA"}
    app.button(key="workspace_start_clone").click().run()
    assert not app.exception
    assert "previous_tool_result" not in app.session_state
    assert app.session_state["cloneone_language"] == "de"


@pytest.mark.parametrize("surface", ["Home", "Tools", "Resources", "Support"])
def test_existing_navigation_selection_is_not_overwritten(surface):
    app = AppTest.from_file(APP, default_timeout=30)
    app.session_state["showcase_top_nav_v2137"] = surface
    app.run()
    assert not app.exception
    assert app.session_state["showcase_top_nav_v2137"] == surface


def test_unknown_navigation_value_recovers_to_workspace():
    app = AppTest.from_file(APP, default_timeout=30)
    app.session_state["showcase_top_nav_v2137"] = "removed-page"
    app.run()
    assert not app.exception
    assert app.session_state["showcase_top_nav_v2137"] == "Workspace"
