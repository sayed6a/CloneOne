import pytest

from cloneone.desktop import item_reader
from cloneone.desktop.item_reader import (
    SEQUENCE_EXTENSIONS,
    TRACE_EXTENSIONS,
    item_kind,
    read_item,
    summarize,
)
from cloneone.legacy import ab1_tools
from cloneone.services import sequence_io


def test_extension_lists_match_the_spec():
    assert SEQUENCE_EXTENSIONS == (
        ".gb",
        ".gbk",
        ".genbank",
        ".ape",
        ".fasta",
        ".fa",
        ".fas",
        ".fna",
        ".ffn",
        ".faa",
        ".pep",
        ".embl",
        ".dna",
        ".gp",
        ".gpt",
        ".txt",
        ".seq",
    )
    assert TRACE_EXTENSIONS == (".ab1", ".abi")


def test_item_kind(tmp_path):
    assert item_kind(tmp_path / "x.GB") == "sequence"
    assert item_kind(tmp_path / "x.ab1") == "trace"
    assert item_kind(tmp_path / "map.png") == "attachment"


def test_circular_genbank_summary(tmp_path, write_genbank):
    path = write_genbank(
        tmp_path / "pX.gb",
        "ATGC" * 500,
        topology="circular",
        features=[("CDS", 10, 400, 1, "KanR")],
    )
    summary = summarize(path, read_item(path))
    assert (summary.type_label, summary.length, summary.unit, summary.topology) == (
        "Circular DNA",
        2000,
        "bp",
        "circular",
    )
    assert "KanR" in summary.search_text


def test_long_linear_dna(tmp_path):
    path = tmp_path / "EGFP.fasta"
    path.write_text(">EGFP\n" + "ATG" * 240 + "\n", encoding="utf-8")
    summary = summarize(path, read_item(path))
    assert (summary.type_label, summary.length, summary.unit) == ("Linear DNA", 720, "bp")


def test_short_linear_dna_is_an_oligo(tmp_path):
    path = tmp_path / "F.fasta"
    path.write_text(">F\nCCGCATATGGTGAGCAAGGGCGAGGAG\n", encoding="utf-8")
    summary = summarize(path, read_item(path))
    assert (summary.type_label, summary.length, summary.unit) == ("Oligo", 27, "nt")


def test_protein_fasta(tmp_path):
    path = tmp_path / "EGFP protein.fasta"
    path.write_text(">EGFP\nMVSKGEELFTGVVPILVELDGDVNGHKFSV\n", encoding="utf-8")
    summary = summarize(path, read_item(path))
    assert (summary.type_label, summary.length, summary.unit) == ("Protein", 30, "aa")


def test_multi_record_reports_count(tmp_path):
    path = tmp_path / "set.fasta"
    path.write_text(">a\nATGCATGCATGC\n>b\nGGCC\n>c\nTTAA\n", encoding="utf-8")
    content = read_item(path)
    assert len(content.documents) == 3
    assert summarize(path, content).description == "3 records"


def test_multi_record_with_description_appends_count(tmp_path):
    path = tmp_path / "set.fasta"
    path.write_text(">a first insert\nATGCATGCATGC\n>b\nGGCC\n", encoding="utf-8")
    assert summarize(path, read_item(path)).description == "a first insert · 2 records"


def test_read_item_reports_unreadable_file(tmp_path):
    path = tmp_path / "bad.gb"
    path.write_text("LOCUS garbage\nnot genbank at all\n", encoding="utf-8")
    content = read_item(path)
    assert content.documents == [] and content.error
    assert summarize(path, content).description == content.error


def test_read_item_reports_parser_error(monkeypatch, tmp_path):
    path = tmp_path / "x.gb"
    path.write_text("anything", encoding="utf-8")

    def broken(*args, **kwargs):
        raise ValueError("bad header on line 1")

    monkeypatch.setattr(sequence_io, "parse_project_sequence", broken)
    content = read_item(path)
    assert "bad header on line 1" in content.error


def test_read_item_explains_errors_without_message(monkeypatch, tmp_path):
    """Biopython's AB1 reader stops some real chromatograms with a bare AssertionError."""
    path = tmp_path / "read.ab1"
    path.write_bytes(b"ABIF")

    def broken(raw, name):
        raise AssertionError()

    monkeypatch.setattr(ab1_tools, "parse_ab1_bytes", broken)
    error = read_item(path).error
    assert error == (
        "CloneOne could not read this file: the AB1 chromatogram reader (Biopython) "
        "rejected one of its data blocks."
    )


def test_zero_byte_file_is_an_error(tmp_path):
    path = tmp_path / "empty.fasta"
    path.write_bytes(b"")
    assert read_item(path).error == "This file is empty."


def test_read_item_refuses_files_over_25_mib(monkeypatch, tmp_path):
    path = tmp_path / "huge.fasta"
    with path.open("wb") as handle:
        handle.truncate(25 * 2**20 + 1)
    called = []
    monkeypatch.setattr(sequence_io, "parse_project_sequence", lambda *a, **k: called.append(1))
    content = read_item(path)
    assert content.too_large and not called
    assert "25 MB" in content.error


def test_trace_uses_ab1_parser(monkeypatch, tmp_path):
    path = tmp_path / "read.ab1"
    path.write_bytes(b"ABIF fake")
    record = ab1_tools.AB1Record(
        name="read.ab1",
        sequence="ACGT" * 10,
        qualities=[30] * 40,
        peak_locations=list(range(40)),
        traces={b: [] for b in "ACGT"},
        channel_order="GATC",
        source_tags={},
    )
    monkeypatch.setattr(ab1_tools, "parse_ab1_bytes", lambda raw, name: record)
    content = read_item(path)
    assert content.trace is record
    summary = summarize(path, content)
    assert (summary.type_label, summary.length, summary.unit) == ("Sanger read", 40, "bases")


@pytest.mark.parametrize(
    "name,label",
    [("map.png", "Image"), ("table.csv", "Table"), ("report.pdf", "PDF"), ("notes.docx", "File")],
)
def test_attachments(tmp_path, name, label):
    path = tmp_path / name
    path.write_bytes(b"x")
    content = read_item(path)
    assert content.documents == [] and content.error == ""
    assert summarize(path, content).type_label == label


def test_reader_module_does_not_import_qt():
    assert "PySide6" not in item_reader.__dict__
