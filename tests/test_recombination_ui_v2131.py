from pathlib import Path


def _source():
    return (Path(__file__).resolve().parents[1] / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")


def test_homology_inputs_have_visible_names_and_single_optional_internal_fragment():
    source=_source()
    assert 'st.markdown("**Left homology arm**")' in source
    assert 'st.markdown("**Right homology arm**")' in source
    assert 'Include GOI / selection marker inside homology arms' in source
    assert 'st.markdown("**GOI / selection marker inside homology arms**")' in source
    assert 'Selection design",["Markerless","Include selection marker"]' not in source
    assert 'Selection marker label' not in source
    assert 'Selection-marker DNA sequence' not in source
