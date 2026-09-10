from pathlib import Path


def test_recombination_to_restriction_uses_pre_rerun_callback():
    workbench = Path(__file__).parents[1] / "cloneone" / "ui" / "workbench.py"
    source = workbench.read_text(encoding="utf-8")

    assert "def _send_recombination_to_restriction(sequence):" in source
    assert "on_click=_send_recombination_to_restriction" in source
    assert "args=(design.construct,)" in source

    # Regression guard for StreamlitAPIException: the button body must not
    # assign to cloning_method_v27 after the radio widget has been instantiated.
    button_start = source.index('"Save construct and proceed to restriction cloning"')
    nearby = source[button_start : button_start + 500]
    assert 'st.session_state["cloning_method_v27"]=' not in nearby
