from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


def _read(name: str) -> str:
    return (ROOT / "cloneone" / "ui" / name).read_text(encoding="utf-8")


def test_public_showcase_routes_directly_to_tool_workspaces():
    source = _read("application.py")
    showcase = source.index('if surface == "showcase":')
    tools = source.index('workspace = st.session_state.get("cloneone_tools_workspace_v2150"')
    cloning = source.index("runpy.run_path(")
    assert showcase < tools < cloning
    assert "is_authenticated" not in source
    assert 'init_globals={"CLONEONE_EMBEDDED_SHELL": True}' in source


def test_showcase_has_approved_navigation_and_hover_behavior():
    source = _read("showcase.py")
    assert 'TOP_NAVIGATION = ("Workspace", "Home", "Tools", "Resources", "Support")' in source
    assert '[class*="st-key-showcase_top_"] button:hover' in source
    assert "background: var(--co-active,#0065bd) !important;" in source
    assert "border-radius: 12px !important;" in source
    assert "showcase_launch_tools_v2150" not in source


def test_basic_tools_sidebar_exposes_only_validated_tools():
    source = _read("basic_tools.py")
    for tool in (
        "ORF Finder",
        "Translate",
        "Complement and Reverse",
        "Design Primers",
        "Find Restriction Sites & Map",
        "Illustrate Plasmid/Vector/Multiple CDS",
    ):
        assert f'"{tool}"' in source
    assert "PROJECT_DIRECTORY" not in source
    assert "disabled=unavailable" in source
    assert "Public research beta · no login · memory-only session" in source


def test_showcase_and_basic_tools_open_without_ui_exceptions():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    assert not app.exception
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key=f"showcase_basic_{_stable_key('ORF Finder')}_v2160").click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == "ORF Finder"
    labels = [button.label for button in app.sidebar.button]
    assert labels[:3] == [
        "Back to Tools",
        "Clear all session data",
        "ORF Finder",
    ]
    assert not any("Project Directory" in label for label in labels)


def test_existing_cloning_workspace_opens_without_ui_exceptions():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key=f"showcase_cloning_{_stable_key('GOI Optimization Tool')}_v2160").click().run(timeout=30)
    assert not app.exception
    labels = [button.label for button in app.sidebar.button]
    assert labels[:3] == [
        "Back to Tools",
        "Clear all session data",
        "GOI Optimization Tool",
    ]
    assert "Suggested Cloning Primers" in labels
    assert "Sequenced Construct Validation" in labels
