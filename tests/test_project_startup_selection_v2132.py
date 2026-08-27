from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def test_project_is_not_auto_selected_on_startup():
    source=_source()
    active=source[source.index("def _active_project_name():"):source.index("def _project_file_editor(",source.index("def _active_project_name():"))]
    assert "names[0]" not in active
    assert 'st.session_state["active_project_name_v212"]=""' in active
    assert 'st.session_state.pop("project_name",None)' in active

    select_page=source[source.index("elif active_workflow_tab==TAB_SELECT_DIRECTORY:"):source.index("elif active_workflow_tab==TAB_EXPRESSION:")]
    assert "— Select a project directory —" in select_page
    assert "[placeholder]+names" in select_page
    assert 'index=0' in select_page
    assert 'Use selected directory' in select_page


def test_unselected_save_defaults_to_lazy_untitled_project():
    source=_source()
    save=source[source.index("def _save_to_cloneone_panel("):source.index("with st.sidebar:",source.index("def _save_to_cloneone_panel("))]
    assert 'untitled="Untitled"' in save
    assert "default_project=untitled" in save
    assert "project will be created when you save" in save
    assert "if target is None:" in save
    assert "Save FASTA to CloneOne" in save


def test_workspace_change_clears_stale_project_identity():
    source=_source()
    project_tab=source[source.index("elif active_workflow_tab==TAB_SELECT_DIRECTORY:"):source.index("elif active_workflow_tab==TAB_EXPRESSION:")]
    assert 'st.session_state["active_project_name_v212"]=""' in project_tab
    assert 'st.session_state.pop("project_name",None)' in project_tab
