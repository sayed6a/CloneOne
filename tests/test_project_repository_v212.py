import pytest

from cloneone.legacy.project_repository import (
    MAX_PROJECT_NAME_LENGTH,
    create_project,
    list_files,
    list_projects,
    rename_project,
    save_fasta,
    upload_like,
)


def test_project_creation_uses_single_flat_directory(tmp_path):
    info=create_project(tmp_path,"fliC project")
    assert info.name=="fliC project"
    assert info.path.is_dir()
    children=[p for p in info.path.iterdir() if p.is_dir()]
    assert children==[]


def test_project_name_is_limited_to_15_characters(tmp_path):
    assert MAX_PROJECT_NAME_LENGTH==15
    create_project(tmp_path,"abcdefghijklmno")
    with pytest.raises(ValueError,match="15 characters"):
        create_project(tmp_path,"abcdefghijklmnop")


def test_project_rename_keeps_flat_directory_and_files(tmp_path):
    create_project(tmp_path,"oldproject")
    seq="ATG"+"GCT"*6+"TAA"
    saved=save_fasta(tmp_path,"oldproject",None,"fliC.fasta",seq,header="fliC")
    assert saved.exists()
    info=rename_project(tmp_path,"oldproject","newproject")
    assert info.name=="newproject"
    assert not (tmp_path/"oldproject").exists()
    assert (tmp_path/"newproject"/"fliC.fasta").exists()
    assert not any(p.is_dir() for p in info.path.iterdir())


def test_fasta_save_requires_replace_or_numbered_copy_on_collision(tmp_path):
    create_project(tmp_path,"p1")
    seq="ATG"+"GCT"*6+"TAA"
    first=save_fasta(tmp_path,"p1",None,"fliC_optimize_goi.fasta",seq,header="fliC")
    assert first.name=="fliC_optimize_goi.fasta"
    second=save_fasta(tmp_path,"p1",None,"fliC_optimize_goi.fasta",seq,header="fliC",collision="copy")
    assert second.name=="fliC_optimize_goi_1.fasta"
    replacement="ATG"+"AAA"*6+"TAA"
    replaced=save_fasta(tmp_path,"p1",None,"fliC_optimize_goi.fasta",replacement,header="fliC",collision="replace")
    assert replaced==first
    assert replacement in first.read_text(encoding="utf-8")


def test_project_fasta_can_be_reused_as_upload_like_file(tmp_path):
    create_project(tmp_path,"p1")
    seq="ATGGCTGCTTAA"
    path=save_fasta(tmp_path,"p1",None,"fliC.fasta",seq,header="fliC")
    files=list_files(tmp_path,"p1",None,fasta_only=True)
    assert files==[path]
    uploaded=upload_like(path)
    assert uploaded.name=="fliC.fasta"
    assert b"ATGGCTGCTTAA" in uploaded.read()


def test_legacy_category_argument_still_saves_into_project_root(tmp_path):
    create_project(tmp_path,"p1")
    path=save_fasta(tmp_path,"p1","goi_sequences_files","goi.fasta","ATGGCTTAA",header="goi")
    assert path.parent==tmp_path/"p1"
    assert not (tmp_path/"p1"/"goi_sequences_files").exists()


def test_project_list_returns_created_projects(tmp_path):
    create_project(tmp_path,"B")
    create_project(tmp_path,"a")
    assert [p.name for p in list_projects(tmp_path)]==["a","B"]
