import json

from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    FindingSeverity,
    ResultEnvelope,
    SequenceDocument,
    SourceProvenance,
    ValidationFinding,
)


def test_sequence_document_serialization_is_json_compatible_and_non_destructive():
    document = SequenceDocument(
        name="demo",
        sequence="atgnry",
        source=SourceProvenance(
            method="upload",
            filename="demo.fasta",
            sha256="abc123",
            size_bytes=12,
        ),
        ambiguous_symbols=("R", "Y"),
        original_content=b">demo\nATGNRY\n",
    )

    public_data = document.to_dict()
    assert document.sequence == "ATGNRY"
    assert public_data["length"] == 6
    assert public_data["source"]["method"] == "upload"
    assert "original_content_base64" not in public_data
    json.dumps(public_data)

    archival_data = document.to_dict(include_original=True)
    assert archival_data["original_content_base64"] == "PmRlbW8KQVRHTlJZCg=="


def test_error_finding_controls_document_validity():
    valid = SequenceDocument(name="valid", sequence="ATGC")
    invalid = SequenceDocument(
        name="invalid",
        sequence="ATG?",
        findings=[
            ValidationFinding(
                code="invalid_symbol",
                message="Unsupported symbol",
                severity=FindingSeverity.ERROR,
                position=3,
                symbols=("?",),
            )
        ],
    )
    assert valid.is_valid is True
    assert invalid.is_valid is False


def test_result_envelope_keeps_evidence_separate_from_results():
    result = ResultEnvelope(
        tool_id="test_tool",
        method_version="2.13.6",
        input_ids=["seq_1"],
        results={"value": 42},
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Calculated from the sequence.",
                method="test_method",
            )
        ],
        export_targets=["json"],
        handoff_targets=["review"],
    )
    payload = result.to_dict()
    assert payload["results"] == {"value": 42}
    assert payload["evidence"][0]["kind"] == "direct_sequence_calculation"
    assert payload["handoff_targets"] == ["review"]
    json.dumps(payload)
