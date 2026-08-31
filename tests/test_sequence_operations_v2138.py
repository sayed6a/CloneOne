from cloneone.core.contracts import EvidenceKind, MoleculeType, SequenceDocument, SourceProvenance
from cloneone.services.sequence_operations import (
    SequenceOperation,
    build_sequence_handoff,
    complement_iupac,
    fasta_export,
    map_interval_to_output,
    reverse_complement_iupac,
    reverse_iupac,
    run_sequence_operations,
)


def _document(sequence="ACGTRYSWKMBDHVN", **kwargs):
    return SequenceDocument(
        name="iupac_demo",
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(method="test", filename="demo.fasta", format="FASTA"),
        **kwargs,
    )


def test_all_iupac_dna_symbols_have_the_correct_complement():
    sequence = "ACGTRYSWKMBDHVN"
    expected = "TGCAYRSWMKVHDBN"
    assert complement_iupac(sequence) == expected
    assert complement_iupac(expected) == sequence
    assert complement_iupac("acgt rysw\n kmbdhvn") == expected


def test_reverse_and_reverse_complement_are_independent_operations():
    sequence = "ACGTRYSWKMBDHVN"
    assert reverse_iupac(sequence) == sequence[::-1]
    assert reverse_complement_iupac(sequence) == complement_iupac(sequence)[::-1]
    assert reverse_complement_iupac(reverse_complement_iupac(sequence)) == sequence


def test_invalid_symbols_are_rejected_instead_of_stripped():
    try:
        complement_iupac("ATGC-Z")
    except ValueError as exc:
        assert "Unsupported DNA symbol(s): -, Z" in str(exc)
    else:
        raise AssertionError("Unsupported symbols must fail validation.")


def test_result_envelope_is_deterministic_auditable_and_deduplicates_actions():
    document = _document("ATGCRYN")
    result = run_sequence_operations(
        document,
        [SequenceOperation.COMPLEMENT, "Reverse complement", "Complement"],
    )
    rows = result.results["operations"]
    assert [row["operation"] for row in rows] == ["Complement", "Reverse complement"]
    assert rows[0]["output_sequence"] == "TACGYRN"
    assert rows[1]["output_sequence"] == "NRYGCAT"
    assert result.evidence[0].kind is EvidenceKind.DIRECT_CALCULATION
    assert result.references[0].doi == "10.1093/nar/13.9.3021"
    assert result.export_targets == ["FASTA", "plain_text", "project"]


def test_non_dna_and_empty_operation_requests_are_rejected():
    rna = SequenceDocument(name="rna", sequence="AUGC", molecule_type=MoleculeType.RNA)
    for document, operations, expected in (
        (rna, ["Complement"], "DNA input only"),
        (_document("ATGC"), [], "Select at least one"),
    ):
        try:
            run_sequence_operations(document, operations)
        except ValueError as exc:
            assert expected in str(exc)
        else:
            raise AssertionError("Invalid requests must be rejected.")


def test_reverse_coordinate_mapping_uses_internal_half_open_intervals():
    assert map_interval_to_output("Complement", 2, 6, 10) == (2, 6)
    assert map_interval_to_output("Reverse", 2, 6, 10) == (4, 8)
    assert map_interval_to_output("Reverse complement", 2, 6, 10) == (4, 8)


def test_typed_handoff_preserves_exact_output_and_parent_provenance():
    document = _document(
        "ATGCRY",
        features=[{"type": "CDS", "start": 0, "end": 6, "strand": 1}],
    )
    result = run_sequence_operations(document, ["Reverse complement"])
    handoff = build_sequence_handoff(
        document,
        result,
        "Reverse complement",
        target_tool="Translate",
    )
    row = result.results["operations"][0]
    assert handoff.document.sequence == row["output_sequence"]
    assert handoff.document.length == document.length
    assert handoff.document.source.metadata["parent_record_id"] == document.record_id
    assert handoff.document.source.metadata["parent_result_id"] == result.result_id
    assert handoff.document.source.metadata["coordinate_transform"]["reversed"] is True
    assert handoff.document.features == []
    assert handoff.document.findings[0].code == "source_features_not_transferred"


def test_fasta_export_wraps_and_preserves_iupac_symbols():
    sequence = "ACGTRYSWKMBDHVN" * 6
    exported = fasta_export("Demo sequence", "Complement", sequence)
    lines = exported.splitlines()
    assert lines[0] == ">Demo_sequence_complement"
    assert len(lines[1]) == 80
    assert "".join(lines[1:]) == sequence
