from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text()


def test_final_review_shows_preserved_source_record_metadata_and_feature_locations():
    source=_source()
    assert 'Source record metadata' in source
    assert 'source_annotations' in source
    assert 'source_record_id' in source
    assert '"Location":f.get("location") or _feature_range_text(f)' in source
    assert '← antisense' in source
    assert '→ sense' in source


def test_project_directory_has_create_but_no_rename_control():
    source=_source()
    project=source[source.index('if active_workflow_tab==TAB_PROJECTS:'):source.index('elif active_workflow_tab==TAB_EXPRESSION:')]
    assert 'Create project directory' in project
    assert 'Rename project' not in project
