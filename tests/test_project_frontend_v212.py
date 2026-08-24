from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text()


def test_main_workflows_include_vertical_project_directory_navigation():
    source=_source()
    assert 'TAB_PROJECTS="Project Directory"' in source
    assert 'WORKFLOW_TABS=[TAB_PROJECTS,TAB_EXPRESSION,TAB_INPUTS,TAB_CONSTRUCT,TAB_VERIFICATION]' in source
    assert 'with st.sidebar:' in source
    assert '### CloneOne workspace' in source
    assert 'cols=st.columns(len(WORKFLOW_TABS))' not in source


def test_project_directory_has_fixed_folders_and_project_management():
    source=_source()
    for token in [
        'goi_sequences_files',
        'vectors_sequences_files',
        'cloned_sequences_files',
        'sequenced_data_files',
        'Create new project',
        'Rename project',
        'Save to CloneOne',
    ]:
        assert token in source


def test_workflow_inputs_can_load_cloneone_project_fasta():
    source=_source()
    assert 'CloneOne project FASTA' in source
    assert 'Select GOI FASTA from active project' in source
    assert 'Select vector FASTA from active project' in source
    assert 'Select sequenced-vector FASTA from active project' in source


def test_workflow_outputs_use_context_specific_save_folders():
    source=_source()
    assert 'save_optimized_goi' in source
    assert 'save_restriction_clone' in source
    assert 'save_final_reviewed_vector' in source
    assert 'save_confirmed_sequenced_vector' in source
    assert 'Replace existing file' in source
    assert 'Save as copy' in source
