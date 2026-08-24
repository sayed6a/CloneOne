from pathlib import Path

from project_repository import (
    PROJECT_SUBFOLDERS,
    create_project,
    list_projects,
    rename_project,
    save_fasta,
    list_files,
    upload_like,
)


def test_project_creation_has_fixed_lowercase_sequence_folders(tmp_path):
    info=create_project(tmp_path,"fliC project")
    assert info.name=="fliC project"
    assert tuple(info.folders)==PROJECT_SUBFOLDERS
    for name in PROJECT_SUBFOLDERS:
        assert name==name.lower()
        assert (info.path/name).is_dir()


def test_project_can_be_renamed_without_renaming_fixed_folders(tmp_path):
    create_project(tmp_path,"old project")
    info=rename_project(tmp_path,"old project","new project")
    assert info.name=="new project"
    assert not (tmp_path/"old project").exists()
    for name in PROJECT_SUBFOLDERS:
        assert (info.path/name).is_dir()


def test_fasta_save_requires_replace_or_numbered_copy_on_collision(tmp_path):
    create_project(tmp_path,"p1")
    seq="ATG"+"GCT"*6+"TAA"
    first=save_fasta(tmp_path,"p1","goi_sequences_files","fliC_optimize_goi.fasta",seq,header="fliC")
    assert first.name=="fliC_optimize_goi.fasta"
    second=save_fasta(tmp_path,"p1","goi_sequences_files","fliC_optimize_goi.fasta",seq,header="fliC",collision="copy")
    assert second.name=="fliC_optimize_goi_1.fasta"
    replacement="ATG"+"AAA"*6+"TAA"
    replaced=save_fasta(tmp_path,"p1","goi_sequences_files","fliC_optimize_goi.fasta",replacement,header="fliC",collision="replace")
    assert replaced==first
    assert replacement in first.read_text()


def test_project_fasta_can_be_reused_as_upload_like_file(tmp_path):
    create_project(tmp_path,"p1")
    seq="ATGGCTGCTTAA"
    path=save_fasta(tmp_path,"p1","vectors_sequences_files","vector.fasta",seq,header="vector")
    files=list_files(tmp_path,"p1","vectors_sequences_files",fasta_only=True)
    assert files==[path]
    uploaded=upload_like(path)
    assert uploaded.name=="vector.fasta"
    assert b"ATGGCTGCTTAA" in uploaded.read()


def test_project_list_returns_created_projects(tmp_path):
    create_project(tmp_path,"B")
    create_project(tmp_path,"a")
    assert [p.name for p in list_projects(tmp_path)]==["a","B"]
