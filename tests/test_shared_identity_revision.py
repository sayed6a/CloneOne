from cloneone.legacy.sequence_utils import (
    coding_boundary_summary,
    reverse_complement,
    sequence_orientation_summary,
)
from cloneone.services.sequence_io import (
    document_from_legacy_record,
    parse_pasted_sequences,
    rename_sequence_document,
    sequence_metadata,
)


def test_fasta_and_structured_paste_identity_preserves_sequence():
    fasta = ">record_1 [gene=fimH] [organism=Escherichia coli]\nATGAAATAA"
    doc = parse_pasted_sequences(fasta)[0]
    assert doc.name == "fimH"
    assert sequence_metadata(doc)["organism"] == "Escherichia coli"
    assert doc.original_content == fasta.encode()
    pasted = parse_pasted_sequences("Gene: GAPDH\nOrganism: Homo sapiens\nSequence: ATGAAATAA")[0]
    assert pasted.sequence == "ATGAAATAA"
    assert pasted.name == "GAPDH"
    assert sequence_metadata(pasted)["organism"] == "Homo sapiens"


def test_uniprot_header_gene_and_organism_are_explicit_fields():
    doc = parse_pasted_sequences(">sp|P00001|EXAMPLE_HUMAN Example protein OS=Homo sapiens OX=9606 GN=GAPDH PE=1 SV=1\nMKWVTFISLLFLFSSAYSR")[0]
    assert doc.name == "GAPDH"
    assert sequence_metadata(doc)["organism"] == "Homo sapiens"


def test_selected_gene_preferred_over_other_genes_and_edit_invalidates_identity():
    first = {"type":"CDS", "qualifiers":{"gene":["other"]}}
    chosen = {"type":"CDS", "qualifiers":{"gene":["fimH"]}}
    data = {"name":"genome", "sequence":"ATGAAATAA", "features":[first,chosen], "selected_feature":chosen}
    assert sequence_metadata(data)["gene_name"] == "fimH"
    data.pop("selected_feature")
    assert sequence_metadata(data)["gene_name"] == ""
    doc = document_from_legacy_record(data)
    changed = rename_sequence_document(doc,"fimH_variant","Escherichia coli")
    assert changed.record_id != doc.record_id
    assert doc.name == "genome"
    assert changed.sequence == doc.sequence and changed.features == doc.features
    assert sequence_metadata(changed)["original_name"] == "genome"


def test_cds_screen_preserves_ambiguity_and_rejects_internal_stop():
    ambiguous = coding_boundary_summary("ATGNAAATAA")
    assert ambiguous["length"] == 10 and not ambiguous["complete_cds_candidate"]
    assert sequence_orientation_summary("ATGAAATAA")["orientation"] == "Forward"
    assert sequence_orientation_summary(reverse_complement("ATGAAATAA"))["orientation"] == "Reverse"
    for first in ("ATG","GTG","TTG"):
        assert sequence_orientation_summary(first+"AAA"+"TAA")["orientation"] == "Forward"
    assert not coding_boundary_summary("ATGTAACCCTAA")["complete_cds_candidate"]
    assert "Unknown" in sequence_orientation_summary("ATGAAA")["orientation"]


def test_stop_codons_follow_translation_table():
    assert coding_boundary_summary("ATGTGATAA",11)["internal_stop_positions"] == [4]
    assert coding_boundary_summary("ATGTGATAA",2)["complete_cds_candidate"]
