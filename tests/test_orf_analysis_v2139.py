import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.services.orf_analysis import (
    OrfSettings,
    SequenceClass,
    StartCodonPolicy,
    analyze_orfs,
    build_orf_selection_handoff,
    candidate_by_id,
    codon_alignment_rows,
    resolve_sequence_class,
)
from cloneone.services.sequence_operations import reverse_complement_iupac


def _document(sequence, **kwargs):
    return SequenceDocument(
        name="orf_demo",
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(method="test", format="FASTA"),
        **kwargs,
    )


def _settings(**kwargs):
    defaults = {
        "sequence_class": SequenceClass.PROKARYOTIC,
        "genetic_code": 11,
        "start_codon_policy": StartCodonPolicy.ATG_ONLY,
        "minimum_protein_length": 1,
        "include_partial_orfs": True,
    }
    defaults.update(kwargs)
    return OrfSettings(**defaults)


def _candidate(result, **values):
    return next(
        candidate
        for candidate in result.results["candidates"]
        if all(candidate[key] == value for key, value in values.items())
    )


def test_complete_forward_orf_has_exact_half_open_and_ui_coordinates():
    sequence = "CCCATGAAACCCGGGTAAACC"
    result = analyze_orfs(_document(sequence), _settings())
    candidate = _candidate(result, frame="+1", start_codon="ATG", stop_codon="TAA")
    assert (candidate["start"], candidate["end"]) == (3, 18)
    assert (candidate["ui_start"], candidate["ui_end"]) == (4, 18)
    assert candidate["coding_sequence"] == "ATGAAACCCGGG"
    assert candidate["protein_sequence"] == "MKPG"
    assert candidate["cds_length_nt"] == 12
    assert candidate["orf_span_nt"] == 15
    assert candidate["status"] == "Complete"


def test_reverse_strand_orf_maps_back_to_original_reference_coordinates():
    reverse_orf = reverse_complement_iupac("ATGAAACCCTAA")
    sequence = "GGG" + reverse_orf + "CCC"
    result = analyze_orfs(_document(sequence), _settings())
    candidate = _candidate(result, frame="-1", start_codon="ATG", stop_codon="TAA")
    assert candidate["strand"] == -1
    assert (candidate["start"], candidate["end"]) == (3, 15)
    assert candidate["dna_sequence"] == "ATGAAACCCTAA"
    assert candidate["protein_sequence"] == "MKP"


def test_all_six_frames_are_always_reported():
    result = analyze_orfs(_document("ATGAAATAGCCCTAA"), _settings())
    assert [row["frame"] for row in result.results["six_frames"]] == [
        "+1",
        "+2",
        "+3",
        "-1",
        "-2",
        "-3",
    ]


def test_alternative_start_is_methionine_only_when_table_starts_are_enabled():
    sequence = "GTGAAATAA"
    table_result = analyze_orfs(
        _document(sequence),
        _settings(start_codon_policy=StartCodonPolicy.TABLE_STARTS),
    )
    candidate = _candidate(table_result, frame="+1", start_codon="GTG")
    assert candidate["protein_sequence"] == "MK"

    atg_result = analyze_orfs(_document(sequence), _settings())
    assert not any(
        candidate["start_codon"] == "GTG"
        for candidate in atg_result.results["candidates"]
    )


def test_selected_genetic_code_changes_stop_interpretation():
    sequence = "ATGAAATGATAG"
    bacterial = analyze_orfs(_document(sequence), _settings(genetic_code=11))
    mold_mito = analyze_orfs(_document(sequence), _settings(genetic_code=4))
    bacterial_candidate = _candidate(bacterial, frame="+1", start_codon="ATG")
    mold_candidate = _candidate(mold_mito, frame="+1", start_codon="ATG")
    assert bacterial_candidate["stop_codon"] == "TGA"
    assert bacterial_candidate["protein_sequence"] == "MK"
    assert mold_candidate["stop_codon"] == "TAG"
    assert mold_candidate["protein_sequence"] == "MKW"


@pytest.mark.parametrize(
    ("sequence", "status", "start_complete", "stop_complete"),
    [
        ("ATGAAACCC", "Partial 3′", True, False),
        ("AAACCCTAA", "Partial 5′", False, True),
        ("AAACCCGGG", "Partial at both ends", False, False),
    ],
)
def test_partial_orf_boundaries_are_explicit(sequence, status, start_complete, stop_complete):
    result = analyze_orfs(_document(sequence), _settings())
    candidate = _candidate(result, frame="+1", status=status)
    assert candidate["start_complete"] is start_complete
    assert candidate["stop_complete"] is stop_complete


def test_ambiguous_codon_is_retained_and_translated_to_unknown_when_unresolved():
    result = analyze_orfs(_document("ATGNNNTAA"), _settings())
    candidate = _candidate(result, frame="+1", start_codon="ATG")
    assert candidate["coding_sequence"] == "ATGNNN"
    assert candidate["protein_sequence"] == "MX"
    assert candidate["ambiguous_codon_count"] == 1
    assert any("Ambiguous codons" in warning for warning in result.warnings)


def test_short_orfs_are_ranked_but_not_automatically_rejected():
    result = analyze_orfs(_document("ATGAAATAA"), _settings(minimum_protein_length=1))
    candidate = _candidate(result, frame="+1", start_codon="ATG")
    assert candidate["protein_length_aa"] == 2


def test_partial_orfs_can_be_excluded_completely():
    result = analyze_orfs(
        _document("ATGAAACCC"),
        _settings(include_partial_orfs=False),
    )
    assert result.results["candidates"] == []


def test_annotated_cds_overlap_is_preserved_and_strengthens_ranking():
    sequence = "ATGAAATAACCCATGCCCCCCCTAA"
    document = _document(
        sequence,
        features=[{"type": "CDS", "start": 12, "end": 27, "strand": 1, "label": "known"}],
    )
    result = analyze_orfs(document, _settings())
    annotated = next(
        candidate
        for candidate in result.results["candidates"]
        if candidate["annotation_support"]
    )
    assert annotated["rank"] == 1
    assert annotated["annotation_support"][0]["evidence_label"] == "Annotated feature"
    assert annotated["evidence_summary"].startswith("Annotated coding-feature")


def test_regulatory_findings_use_approved_evidence_labels():
    sequence = "CCCCCCAGGAGGAAAAAAATGAAACCCTAA"
    result = analyze_orfs(_document(sequence), _settings())
    candidate = _candidate(result, frame="+1", start_codon="ATG")
    rbs = next(
        feature
        for feature in candidate["regulatory_features"]
        if feature["feature"] == "Shine–Dalgarno-like sequence"
    )
    assert rbs["evidence_label"] == "Motif match only"
    assert rbs["spacing_nt"] == 6
    assert "not confirmation" in rbs["note"]


def test_eukaryotic_kozak_context_is_labelled_predictive_not_confirmed():
    sequence = "GCCACCATGGGGTAA"
    result = analyze_orfs(
        _document(sequence),
        _settings(sequence_class=SequenceClass.EUKARYOTIC, genetic_code=1),
    )
    candidate = _candidate(result, frame="+1", start_codon="ATG")
    kozak = next(
        feature
        for feature in candidate["regulatory_features"]
        if feature["feature"] == "Kozak initiation context"
    )
    assert kozak["evidence_label"] in {"Strong prediction", "Weak prediction"}
    assert "not confirmed" in kozak["note"]


def test_auto_classification_requires_metadata_instead_of_guessing_from_letters():
    plain = _document("ATGAAATAA")
    assert resolve_sequence_class(plain, SequenceClass.AUTO)["resolved"] == "Unresolved"
    annotated = _document(
        "ATGAAATAA",
        annotations={"organism": "Escherichia coli bacteriophage T7"},
    )
    classification = resolve_sequence_class(annotated, SequenceClass.AUTO)
    assert classification["resolved"] == "Viral/phage"
    assert classification["confidence"] == "Metadata-supported"


def test_codon_alignment_labels_upstream_start_cds_stop_and_downstream():
    document = _document("CCCATGAAACCCTAAGGG")
    result = analyze_orfs(document, _settings())
    candidate = _candidate(result, frame="+1", start_codon="ATG")
    rows = codon_alignment_rows(document, candidate, 11)
    assert [row["region"] for row in rows] == [
        "Upstream",
        "Start codon",
        "Predicted CDS",
        "Predicted CDS",
        "Stop codon",
        "Downstream",
    ]
    assert rows[1]["amino_acid"] == "M"
    assert (rows[1]["start"], rows[1]["end"]) == (3, 6)
    assert (rows[1]["ui_start"], rows[1]["ui_end"]) == (4, 6)


def test_orf_handoff_keeps_original_sequence_and_candidate_coordinates_exactly():
    document = _document("CCCATGAAACCCTAA")
    result = analyze_orfs(document, _settings())
    candidate_id = result.results["best_candidate_id"]
    candidate = candidate_by_id(result, candidate_id)
    handoff = build_orf_selection_handoff(
        document,
        result,
        candidate_id,
        target_tool="Translate",
    )
    assert handoff.document is document
    assert handoff.document.sequence == document.sequence
    assert handoff.candidate["start"] == candidate["start"]
    assert handoff.candidate["end"] == candidate["end"]
    assert handoff.coordinate_system == "0-based half-open"


def test_the_candidate_csv_keeps_one_dialect_for_the_web_pages_and_the_app():
    """Both front ends save this file, so its bytes may not depend on either.

    The columns, the newline, and quoting only where a value needs it were
    what pandas produced here before it was dropped from the Mac app.
    """

    from cloneone.core.contracts import ResultEnvelope
    from cloneone.services.orf_exports import candidate_csv

    def _envelope(candidates):
        return ResultEnvelope(
            tool_id="orf_finder",
            method_version="test",
            input_ids=[],
            results={"candidates": candidates},
        )

    header = (
        "rank,candidate_id,frame,strand,ui_start,ui_end,start_codon,stop_codon,"
        "start_complete,stop_complete,cds_length_nt,status,score,evidence_summary,"
        "regulatory_features"
    )
    empty = candidate_csv(_envelope([]))
    assert empty == header + "\n"

    envelope = _envelope(
        [
            {
                "rank": 1,
                "score": 57.1,
                "start_complete": True,
                # A missing field is an empty cell, not the word None.
                "stop_codon": None,
                # A comma, a quote and a newline each have to survive.
                "evidence_summary": 'Complete, "sure", so\nfar',
            }
        ]
    )
    lines = candidate_csv(envelope).split("\n")
    assert lines[0] == header
    assert lines[-1] == "", "every row ends with a newline"
    body = candidate_csv(envelope)[len(header) + 1 :]
    assert body == '1,,,,,,,,True,,,,57.1,"Complete, ""sure"", so\nfar",\n'
