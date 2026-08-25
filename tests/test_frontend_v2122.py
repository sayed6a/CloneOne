from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text()


def test_project_directory_uses_compact_path_selector_and_all_directory_view():
    source=_source()
    assert '"Project directory path"' in source
    assert 'st.button("Select",use_container_width=True,key="use_workspace_root_v212")' in source
    assert 'type="primary"' not in source[source.index('path_col,select_col='):source.index('with st.container(border=True):',source.index('path_col,select_col='))]
    assert 'Change this path only if you want CloneOne projects stored in a different directory.' in source
    assert 'New directory is:' in source
    assert 'with st.expander("All directory",expanded=True)' in source
    assert 'Save generated FASTA files to a CloneOne project by selecting the project name' in source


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
