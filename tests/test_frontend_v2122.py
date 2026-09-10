from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def test_project_directory_is_disabled_in_public_deployment():
    source=_source()
    workflow=source[source.index('def _workflow_nav():'):source.index('def _section_nav')]
    assert 'TAB_PROJECTS' not in source
    assert 'TAB_SELECT_DIRECTORY' not in source
    assert 'Project Directory' not in workflow
    assert 'Workspace directory path' not in source


def test_clone_goi_frontend_removes_repeated_input_headings_and_explanatory_text():
    source=_source()
    assert '## Choose Cloning Method to Proceed' in source
    assert 'GOI Cloning and Assembly' not in source
    assert 'Cloning / DNA assembly strategy' not in source
    assert 'Restriction cloning workflow' not in source
    assert 'Restriction-cloning workflow' not in source
    assert 'Commercial-site detection is powered by Biopython/REBASE' not in source
    assert 'Vector input method' not in source
    assert 'Insert input method' not in source
    assert 'Upload plasmid/vector' not in source
    assert 'Insert / gene DNA' not in source
    assert '### Plasmid / Vector' in source
    assert '### Insert / GOI' in source
    assert '## Cloning workflow' in source
    assert '#### Workflow' not in source
