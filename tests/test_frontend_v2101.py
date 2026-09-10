from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/'cloneone'/'ui'/'workbench.py').read_text(encoding='utf-8')


def test_v2101_navigation_requests_scroll_to_top_on_workflow_handoff():
    source=_source()
    assert 'def _request_scroll_top()' in source
    assert 'from cloneone.ui.navigation_state import request_top' in source
    assert '_scroll_to_top_if_requested()' in source
    assert 'st.session_state["workflow_tabs"]=TAB_INPUTS\n    _request_scroll_top()' in source


def test_v2101_clone_input_uses_compact_scientific_summary_table():
    source=_source()
    assert 'render_legacy_identity_summary' in source
    summary=(Path(__file__).resolve().parents[1]/'cloneone/ui/sequence_input.py').read_text(encoding='utf-8')
    for label in ['Molecule type','Length','GC content','Orientation']:
        assert label in summary
    assert 'Sequence integrity notes' in source



def test_final_review_is_streamlined_to_two_vertical_steps_then_primer_page():
    source=_source()
    assert 'Input cloned construct / plasmid' in source
    assert 'Another plasmid / clone' not in source
    assert 'Transferred final cloned construct' in source
    assert '"1. Translate cloned vector and verify"' in source
    assert '"2. Annotate final vector"' in source
    assert 'TAB_PRIMERS="Suggested Cloning Primers"' in source
    assert '1 · Imported clone / plasmid' not in source
    assert 'Secondary rough circular overview' not in source
    assert 'Blue = vector backbone; green = GOI.' in source
