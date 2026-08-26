from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/'cloneone'/'ui'/'workbench.py').read_text()


def test_v2101_navigation_requests_scroll_to_top_on_workflow_handoff():
    source=_source()
    assert 'def _request_scroll_top()' in source
    assert 'scroll_top_requested_v2101' in source
    assert '_scroll_to_top_if_requested()' in source
    assert 'st.session_state["workflow_tabs"]=TAB_INPUTS\n    _request_scroll_top()' in source


def test_v2101_clone_input_uses_compact_scientific_summary_table():
    source=_source()
    assert '### Input sequence summary' in source
    for column in ['"Input"','"Name"','"Length (bp)"','"GC (%)"','"5′ codon"','"3′ stop"','"Frame"','"Annotations"']:
        assert column in source
    assert 'Sequence integrity notes' in source


def test_v2101_final_review_is_streamlined_to_three_analysis_sections():
    source=_source()
    assert 'Input Cloned Construct / plasmid' in source
    assert 'Another plasmid / clone' not in source
    assert 'Load imported clone vector' in source
    assert 'Another plasmid / clone' not in source
    assert '("dna","Translate cloned vector and verify")' in source
    assert '("annotate","Annotate final Vector")' in source
    assert '("primers","Suggested Cloning Primers")' in source
    assert '1 · Imported clone / plasmid' not in source
    assert 'Secondary rough circular overview' not in source
    assert 'Blue = vector backbone; green = GOI.' in source
