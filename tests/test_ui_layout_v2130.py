from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/'cloneone'/'ui'/'workbench.py').read_text(encoding='utf-8')


def test_goi_optimization_settings_are_rendered_before_sequence_workspace():
    source=_source()
    block=source[source.index('if active_workflow_tab==TAB_EXPRESSION:'):source.index('elif active_workflow_tab==TAB_INPUTS:')]
    settings=block.index('# ------------------------------ OPTIMIZATION SETTINGS ------------------------------')
    sequence=block.index('# ------------------------------ SEQUENCE WORKSPACE ------------------------------')
    editor=block.index('"GOI DNA sequence"')
    optimize=block.index('"OPTIMIZE GOI"')
    assert settings < sequence < editor < optimize
    for token in ['### Select Hosts','### Start / Stop codons','### Optimize Codons','### Add Tags','### Restriction sites to avoid']:
        assert token in block[:sequence]


def test_goi_sequence_workspace_has_large_editor_and_metrics():
    source=_source()
    assert 'height=320' in source
    assert 'render_legacy_identity_summary(expr_input' in source
    shared=(Path(__file__).resolve().parents[1]/'cloneone/ui/sequence_input.py').read_text(encoding='utf-8')
    for label in ['Molecule type','Length','GC content','Orientation']:
        assert label in shared
