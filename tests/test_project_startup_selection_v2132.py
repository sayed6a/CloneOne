from pathlib import Path

from cloneone.deployment import clear_all_session_data


def test_clear_all_session_data_removes_user_values_and_can_keep_navigation():
    state = {
        "cloneone_surface_v2137": "basic",
        "basic_tools_active_v2137": "ORF Finder",
        "uploaded_sequence": "ATGC",
        "calculated_result": "M",
    }
    clear_all_session_data(state, preserve_navigation=True)
    assert state["cloneone_surface_v2137"] == "basic"
    assert state["basic_tools_active_v2137"] == "ORF Finder"
    assert "uploaded_sequence" not in state
    assert "calculated_result" not in state


def test_project_ui_modules_are_not_shipped():
    root = Path(__file__).resolve().parents[1]
    assert not (root / "cloneone" / "ui" / "project_directory.py").exists()
    assert not (root / "cloneone" / "ui" / "project_actions.py").exists()
