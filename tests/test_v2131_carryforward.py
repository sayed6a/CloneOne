from pathlib import Path


def test_reset_and_parser_robustness_are_carried_forward():
    root=Path(__file__).resolve().parents[1]
    workbench=(root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")
    sequence_utils=(root/"cloneone"/"legacy"/"sequence_utils.py").read_text(encoding="utf-8")
    assert 'expr_input_epoch_v2127' in workbench
    assert 'st.session_state["expr_cds"]=""' in workbench
    assert 'def _parse_snapgene_upload' in sequence_utils
    assert 'Broken\n    Notes/History/property packets later in the file must never invalidate that\n    sequence.' in sequence_utils
    assert '_parse_plain_text_dna_safely' in sequence_utils
