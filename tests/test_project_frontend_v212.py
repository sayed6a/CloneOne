from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def _source() -> str:
    return (ROOT / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")


def test_project_directory_navigation_is_removed_from_public_tools():
    source = _source()
    workflow = source[source.index("def _workflow_nav():"):source.index("def _section_nav")]
    assert "TAB_PROJECTS" not in workflow
    assert "Project Directory" not in workflow
    assert '("CDS Expression Cloning",' in workflow
    assert '("RNA Expression Cloning",' in workflow
    assert '("Post-application Tools",' in workflow


def test_public_inputs_do_not_offer_project_files():
    source = _source()
    assert "Select GOI from CloneOne project" not in source
    assert "Select GOI FASTA from active CloneOne project" not in source
    assert "CloneOne project FASTA" not in source


def test_project_saving_is_replaced_with_download_guidance():
    source = _source()
    save = source[source.index("def _save_to_cloneone_panel("):source.index("with st.sidebar:", source.index("def _save_to_cloneone_panel("))]
    assert "Project saving is disabled in the public beta" in save
    assert "write_text" not in save
    assert "write_bytes" not in save
    assert not (ROOT / "cloneone" / "ui" / "project_directory.py").exists()
