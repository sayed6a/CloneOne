from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text()


def _project_source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"project_directory.py").read_text()


def test_main_workflows_include_vertical_project_directory_navigation():
    source=_source()
    assert 'TAB_PROJECTS="Project Directory"' in source
    assert '("Project",(TAB_PROJECTS,))' in source
    assert '("Tools",(TAB_EXPRESSION,TAB_INPUTS,TAB_CONSTRUCT,TAB_VERIFICATION,TAB_AI_REVIEW))' in source
    assert '("Resources",(TAB_TUTORIAL,TAB_DOWNLOAD,TAB_FAQ))' not in source
    assert '("Company",(TAB_ABOUT,TAB_PRICING,TAB_CONTACT))' not in source
    assert 'with st.sidebar:' in source
    assert 'cols=st.columns(len(WORKFLOW_TABS))' not in source


def test_project_directory_is_flat_and_limits_project_name_length():
    source=_project_source()
    assert 'max_chars=15' in source
    assert 'Saved Project Directories' in source
    assert 'Project files ·' not in source
    assert 'Fixed folders:' not in source


def test_project_fasta_input_is_restricted_to_clone_goi_insert():
    source=_source()
    assert 'Select GOI from CloneOne project' in source
    assert 'Select GOI FASTA from active CloneOne project' in source
    assert 'Select vector FASTA from active project' not in source
    assert 'Select sequenced-vector FASTA from active project' not in source
    assert 'Select cloned-vector FASTA from active project' not in source
    assert 'expr_source=="CloneOne project FASTA"' not in source


def test_project_input_not_offered_for_homology_recombination_helper():
    source=_source()
    helper=source[source.index('def _sequence_input_control('):source.index('active_workflow_tab=_workflow_nav()')]
    assert 'CloneOne project' not in helper.split('"""',2)[-1] or 'not offered here' in helper
    assert 'Paste / edit sequence' not in helper
    assert 'Upload your sequence file' in helper
    assert 'Paste your DNA sequence here...' in helper


def test_save_to_cloneone_is_limited_to_three_requested_outputs():
    source=_source()
    calls=[line for line in source.splitlines() if '_save_to_cloneone_panel(' in line and not line.startswith('def ')]
    assert len(calls)==3
    assert 'save_optimized_goi' in source
    assert 'save_restriction_clone' in source
    assert 'save_recombination_construct' in source
    assert 'save_vector_input' not in source
    assert 'save_insert_input' not in source
    assert 'save_prepared_goi' not in source
    assert 'save_final_reviewed_vector' not in source
    assert 'save_confirmed_sequenced_vector' not in source
    assert 'Replace existing file' in source
    assert 'Save as copy' in source


def test_clone_reset_explicitly_clears_project_goi_selection():
    source=_source()
    reset=source[source.index('def _reset_clone_tab():'):source.index('def _reset_final_review():')]
    assert 'insert_upload_project' in reset
    assert 'previous project FASTA' in reset


def test_project_directory_does_not_offer_project_renaming():
    source=_project_source()
    assert '### Rename project' not in source
    assert 'Rename project' not in source
    assert '_rename_project_callback' not in source
