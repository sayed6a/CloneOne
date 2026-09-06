from pathlib import Path


def test_annotation_input_is_single_clear_section():
    root = Path(__file__).resolve().parents[1]
    workbench = (root / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert '#### Input cloned construct / plasmid' in workbench
    assert '#### Transferred final cloned construct' in workbench
    assert 'if transferred:' in workbench
    assert 'else:\n        st.markdown("#### Input cloned construct / plasmid")' in workbench
    assert 'Another plasmid / clone' not in workbench
    assert '"Cloned vector input",source_options' not in workbench
    assert 'Upload your sequence file' in workbench
