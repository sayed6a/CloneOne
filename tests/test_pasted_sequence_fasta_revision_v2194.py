from io import StringIO

from Bio import SeqIO

from cloneone.core.contracts import MoleculeType
from cloneone.services.export_branding import brand_text_export
from cloneone.services.sequence_io import parse_pasted_sequences


def test_pasted_fasta_treats_first_header_as_metadata_and_removes_layout_gaps():
    pasted = ">fimH [organism=Escherichia coli]\nATG C--R\tYS\n\nWK.M\nBDH VN\n"
    document = parse_pasted_sequences(pasted)[0]
    assert document.name == "fimH"
    assert document.annotations["display_identity"]["organism"] == "Escherichia coli"
    assert document.sequence == "ATGCRYSWKMBDHVN"
    assert document.length == 15
    assert document.original_content == pasted.encode("utf-8")


def test_pasted_headerless_sequence_starts_on_first_line_and_removes_all_layout_gaps():
    pasted = "ATG C--R\tYS\n\nWK.M\nBDH VN"
    document = parse_pasted_sequences(pasted, name="raw_gene")[0]
    assert document.name == "raw_gene"
    assert document.sequence == "ATGCRYSWKMBDHVN"
    assert document.length == 15


def test_pasted_multirecord_protein_fasta_keeps_records_separate_after_gap_removal():
    documents = parse_pasted_sequences(
        ">protein_a metadata\nMK-W VE\n>protein_b\nACD. EF\tGHIK\n"
    )
    assert [document.sequence for document in documents] == ["MKWVE", "ACDEFGHIK"]
    assert all(document.molecule_type is MoleculeType.PROTEIN for document in documents)


def test_fasta_download_starts_with_record_header_and_has_no_cloneone_header_text():
    branded = brand_text_export(
        ">CloneOne_final_optimized_CDS CloneOne_1.3.0\nATGAAATAG\n",
        file_name="optimized.fasta",
        mime="text/plain",
        tool="Optimize GOI",
    )
    assert branded.startswith(">final_optimized_CDS\n")
    assert "cloneone" not in branded.casefold().splitlines()[0]
    records = list(SeqIO.parse(StringIO(branded), "fasta"))
    assert len(records) == 1
    assert str(records[0].seq) == "ATGAAATAG"
