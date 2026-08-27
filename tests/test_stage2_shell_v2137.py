from pathlib import Path
from types import SimpleNamespace

from streamlit.testing.v1 import AppTest

from cloneone.ui import project_directory

ROOT = Path(__file__).resolve().parents[1]


def _read(name):
    return (ROOT / "cloneone" / "ui" / name).read_text(encoding="utf-8")


def test_public_showcase_precedes_authentication_and_tool_workspaces():
    source = _read("application.py")
    showcase = source.index('if surface == "showcase":')
    auth_gate = source.index("elif not is_authenticated():")
    basic = source.index('elif surface == "basic":')
    cloning = source.index("runpy.run_path(")
    assert showcase < auth_gate < basic < cloning
    assert 'init_globals={"CLONEONE_EMBEDDED_SHELL": True}' in source


def test_showcase_has_approved_navigation_and_hover_behavior():
    source = _read("showcase.py")
    assert 'TOP_NAVIGATION = ("Home", "Tools", "Resources", "Support")' in source
    assert '(("overview", "CloneOne Overview"), ("about", "About"))' in source
    assert '(("tutorial", "Tutorial"), ("downloads", "Downloads"))' in source
    assert '(("contact", "Contact & Support"), ("faq", "FAQ & Comments"))' in source
    assert '[class*="st-key-showcase_top_"] button:hover' in source
    assert "background: #0065bd !important;" in source
    assert "border-radius: 12px !important;" in source
    assert '[class*="st-key-showcase_auth_"] button' in source


def test_authentication_uses_oidc_and_defines_no_password_storage_form():
    source = _read("auth_ui.py")
    assert "st.login(" in source
    assert "configured identity provider" in source
    assert "CloneOne does not store passwords" in source
    assert "st.text_input(\"Password" not in source
    assert "encrypt" not in source.lower()


def test_basic_tools_sidebar_matches_the_approved_unified_workspace():
    source = _read("basic_tools.py")
    expected = (
        "Project Directory",
        "ORF Finder",
        "Translate",
        "Complement and Reverse",
        "Design Primers",
        "Restriction Mapper",
        "Plasmid Mapper",
        "Design Plasmid",
        "CRISPR-Cas Guide RNA and PAM Finder",
        "Cloning Strategy Guide",
        "Genome Integration Guide",
        "CRISPR-Cas System Guide",
        "Biological Parts Database",
    )
    for label in expected:
        assert f'"{label}"' in source
    assert "No scientific calculation is enabled in this Stage 2 shell" in source
    assert "CloneOne will not present placeholder output as a scientific result" in source


def test_project_directory_panel_order_and_path_semantics_are_explicit():
    source = _read("project_directory.py")
    description = source.index('st.markdown("### Description")')
    create = source.index('st.markdown("### Create New Project Directory")')
    select = source.index('st.markdown("### Select Existing Project Directory")')
    saved = source.index('st.markdown("### Saved Project Directories")')
    active = source.index('st.markdown("### Active project directory")')
    workspace = source.index('st.markdown("### Active workspace")')
    assert description < create < select < saved < active < workspace
    assert '"Workspace location for new project"' in source
    assert "Its stored path is read-only here" in source
    assert 'with st.expander("Change active workspace"' in source


def test_changing_workspace_clears_stale_project_identity(tmp_path, monkeypatch):
    session_state = {
        project_directory.ACTIVE_PROJECT_KEY: "stale_project",
        project_directory.LEGACY_PROJECT_KEY: "stale_project",
    }
    monkeypatch.setattr(
        project_directory,
        "st",
        SimpleNamespace(session_state=session_state),
    )
    root = project_directory.change_workspace(tmp_path / "new_workspace")
    assert root.is_dir()
    assert session_state[project_directory.WORKSPACE_KEY] == str(root)
    assert session_state[project_directory.ACTIVE_PROJECT_KEY] == ""
    assert project_directory.LEGACY_PROJECT_KEY not in session_state


def test_showcase_and_basic_tools_open_without_ui_exceptions():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    assert not app.exception
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key="showcase_open_basic_v2137").click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == "Project Directory"
    assert [button.label for button in app.sidebar.button][:4] == [
        "Back to showcase",
        "Project Directory",
        "ORF Finder",
        "Translate",
    ]


def test_public_showcase_is_available_but_tools_are_login_gated(monkeypatch):
    monkeypatch.setenv("CLONEONE_AUTH_MODE", "required")
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    assert not app.exception
    assert [button.label for button in app.button][:4] == [
        "Home",
        "Tools",
        "Resources",
        "Support",
    ]
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key="showcase_open_basic_v2137").click().run(timeout=30)
    assert not app.exception
    assert any("Free use — login required" in item.value for item in app.markdown)
    assert "ORF Finder" not in [button.label for button in app.sidebar.button]


def test_existing_cloning_workspace_opens_without_ui_exceptions():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key="showcase_open_cloning_v2137").click().run(timeout=30)
    assert not app.exception
    labels = [button.label for button in app.sidebar.button]
    assert labels[:3] == ["Back to showcase", "Project Directory", "GOI Optimization Tool"]
    assert labels[-1] == "AI Review"
