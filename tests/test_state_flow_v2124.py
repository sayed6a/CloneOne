from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/'cloneone'/'ui'/'workbench.py').read_text(encoding='utf-8')


def test_reset_chain_is_directional_and_upstream_preserving():
    source=_source()
    assert 'def _reset_optimize_goi():' in source
    assert 'Reset GOI Optimization Tool",width="stretch",on_click=_reset_optimize_goi' in source

    clone=source[source.index('def _reset_clone_tab():'):source.index('def _reset_final_review():')]
    assert 'expression_insert_for_cloning' in clone
    assert 'workflow_tabs"]=TAB_INPUTS' in clone

    review=source[source.index('def _reset_final_review():'):source.index('def _reset_verification():')]
    assert 'prefixes=("review_"' in review
    assert 'prefixes=("suggested_cloning_primer_",)' in review
    assert 'workflow_tabs"]=TAB_CONSTRUCT' in review

    verify=source[source.index('def _reset_verification():'):source.index('def _go_to_workflow_tab', source.index('def _reset_verification():'))]
    assert 'workflow_tabs"]=TAB_VERIFICATION' in verify
    assert 'expr_' not in verify


def test_optimize_upload_can_restore_empty_field_with_same_file_signature():
    source=_source()
    assert 'or not current_expr' in source
    assert 'expr_loaded_sequence_v2124' in source
    assert 'expr_loaded_record_v2124' in source


def test_new_nonempty_goi_invalidates_stale_results_and_downstream_only():
    source=_source()
    assert 'def _invalidate_expression_results_for_new_input():' in source
    assert 'expr_input_fingerprint_v2124' in source
    helper=source[source.index('def _invalidate_expression_results_for_new_input():'):source.index('def _reset_all_analysis():')]
    assert 'expression_insert_for_cloning' in helper
    assert '_clear_clone_and_downstream_results()' in helper
    assert 'expr_cds' not in helper


def test_actionable_state_recovery_message_is_present():
    source=_source()
    assert 'If this window appears out of sync or an input does not refresh' in source
    assert '_workflow_error("Enter a valid CDS before running expression design.", "Reset GOI Optimization Tool")' in source



def test_optimize_reset_clears_visible_dna_and_rotates_uploader_identity():
    source=_source()
    block=source[source.index('def _reset_optimize_goi():'):source.index('def _reset_clone_tab():')]
    assert 'st.session_state["expr_cds"]=""' in block
    assert 'expr_input_epoch_v2127' in block
    assert 'expr_upload_open_v2123' in block
    assert 'key=f"expr_sequence_upload_' in source
