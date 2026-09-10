import pytest
from Bio.Seq import Seq

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.services.eukaryotic_analysis import (
    TRANSCRIPT_ALIGNMENT_INPUT_TYPE,
    align_transcript_to_genome,
    document_with_annotation_text,
    eukaryotic_sequence_csv,
    gene_model_png,
    inspect_eukaryotic_sequence,
    parse_bed12_annotations,
    parse_gff_annotations,
    ucsc_browser_url,
)


def _dna(sequence: str, name: str = "fixture") -> SequenceDocument:
    return SequenceDocument(
        name=name,
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(method="test"),
    )


def test_annotation_formats_are_validated_and_do_not_mutate_source():
    gff = "chr1\tsrc\texon\t5\t12\t.\t+\t.\tID=e1;Parent=tx1\nchr1\tsrc\texon\t21\t30\t.\t+\t.\tID=e2;Parent=tx1"
    assert any(
        len(item.get("parts", [])) == 2
        for item in parse_gff_annotations(gff, sequence_length=40, seqid="chr1")
    )
    bed = "chr1\t4\t30\ttx1\t0\t+\t4\t30\t0\t2\t8,10,\t0,16,"
    assert len(parse_bed12_annotations(bed, sequence_length=40)[0]["parts"]) == 2
    with pytest.raises(ValueError, match="outside"):
        parse_bed12_annotations(bed, sequence_length=20)
    source = _dna("A" * 40)
    annotated = document_with_annotation_text(source, gff, filename="model.gff3", seqid="chr1")
    assert not source.features and annotated.features


def test_transcript_alignment_supports_both_strands_without_auto_translation():
    exon1, exon2 = "ATG" + "AAA" * 8, "CCC" * 4 + "TAA"
    transcript = _dna(exon1 + exon2, "tx")
    gene = exon1 + "GT" + "T" * 30 + "AG" + exon2
    for genome_sequence, expected_strand in (
        ("GGGG" + gene + "CCCC", 1),
        ("GGGG" + str(Seq(gene).reverse_complement()) + "CCCC", -1),
    ):
        genome = _dna(genome_sequence, "gene")
        model = align_transcript_to_genome(genome, transcript, minimum_block_nt=9)
        assert model["strand"] == expected_strand
        assert model["joined_sequence"] == transcript.sequence
        assert len(model["exons"]) == 2
    result = inspect_eukaryotic_sequence(
        genome,
        input_type=TRANSCRIPT_ALIGNMENT_INPUT_TYPE,
        host_profile="HEK293",
        transcript_document=transcript,
    )
    assert result.results["cds_candidates"] and "protein_sequence" not in result.results
    assert transcript.sequence not in eukaryotic_sequence_csv(result)


def test_gene_model_png_and_coordinate_only_ucsc_link():
    genome = _dna("ATG" + "AAA" * 20 + "TAA", "gene")
    result = inspect_eukaryotic_sequence(
        genome, input_type="Coding sequence (CDS/cDNA)", host_profile="HEK293"
    )
    assert gene_model_png(
        result.results["splice_models"], sequence_length=genome.length, title="gene"
    ).startswith(b"\x89PNG")
    assert "position=chr11:1-1000" in ucsc_browser_url(
        assembly="hg38", chromosome="chr11", start=1, end=1000
    )
    with pytest.raises(ValueError):
        ucsc_browser_url(assembly="hg38&bad=1", chromosome="chr1", start=1, end=2)
