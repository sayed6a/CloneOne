"""The RNA guardrail must not lose a record's evidence without saying so.

``_rna_guardrail_document`` caught every conversion failure with ``except: pass`` and
rebuilt the document from the bare sequence. Imported annotations are the detector's
strongest evidence, so an annotated tRNA/rRNA gene whose record failed to convert was
silently screened as an unannotated sequence: ``is_rna_like`` became False and the
"use RNA Expression Cloning instead" warning never appeared, leaving a functional RNA
gene to be processed by the CDS expression workflow.
"""
import copy

import pytest

from cloneone.services.rna_analysis import (
    guardrail_document_from_record,
    lightweight_rna_detection,
)

TRNA = (
    "GCGGATTTAGCTCAGTTGGGAGAGCGCCAGACTGAAGATCTGGAGGTCCTGTGTTCGATCCACAGAATTCGCACCA"
)
CDS = "ATG" + "GCT" * 40 + "TAA"


def record(**overrides):
    base = {
        "name": "tRNA-Ala gene",
        "sequence": TRNA,
        "selected_sequence": TRNA,
        "format": "genbank",
        "topology": "linear",
        "description": "Alanine tRNA",
        "features": [{"type": "tRNA", "label": "tRNA-Ala", "start": 0, "end": len(TRNA),
                      "strand": 1, "qualifiers": {"product": ["tRNA-Ala"]}}],
        "annotations": {"molecule_type": "DNA"},
    }
    base.update(overrides)
    return base


def screen(sequence, legacy_record):
    document, note = guardrail_document_from_record(sequence, copy.deepcopy(legacy_record))
    detection = lightweight_rna_detection(document) if document else {}
    return document, note, detection


def test_a_readable_record_is_converted_whole_and_reports_nothing():
    document, note, detection = screen(TRNA, record())
    assert note == ""
    assert document.name == "tRNA-Ala gene"
    assert len(document.features) == 1
    assert detection["is_rna_like"] is True
    assert detection["rna_class"] == "tRNA"


# Each field below breaks document_from_legacy_record while leaving the feature
# table intact, which is exactly where the annotation evidence lives.
@pytest.mark.parametrize("field,value", [
    ("snapgene", ["not", "a", "mapping"]),
    ("annotations", ["molecule_type", "DNA"]),
    ("dbxrefs", 5),
])
def test_a_partly_unreadable_record_keeps_its_rna_evidence_and_says_so(field, value):
    document, note, detection = screen(TRNA, record(**{field: value}))
    # The guardrail still fires: this is the behaviour that was lost.
    assert detection["is_rna_like"] is True
    assert detection["rna_class"] == "tRNA"
    assert len(document.features) == 1
    assert "could not be read in full" in note
    assert "annotations were kept" in note


def test_an_unusable_feature_table_is_reported_rather_than_passed_over():
    document, note, detection = screen(TRNA, record(features="tRNA"))
    assert detection["is_rna_like"] is False
    assert document.features == []
    assert "could not be read in full" in note
    assert "sequence alone" in note


def test_annotations_are_not_reused_for_a_sequence_they_do_not_describe():
    # The text was edited after import, so the record's coordinates no longer apply
    # and its features must not be attached to the shorter sequence.
    document, note, _ = screen(TRNA[:-5], record(dbxrefs=5))
    assert document.features == []
    assert note == ""


def test_a_plain_sequence_without_a_record_is_unchanged():
    document, note, detection = screen(TRNA, None)
    assert note == ""
    assert document.features == []
    assert detection["is_rna_like"] is False


def test_no_sequence_yields_no_document():
    assert guardrail_document_from_record("", record()) == (None, "")


def test_rna_molecule_type_is_still_inferred_from_u_only_sequences():
    document, _ = guardrail_document_from_record(TRNA.replace("T", "U"))
    assert document.molecule_type.value == "RNA"


@pytest.mark.parametrize("legacy", [
    {"name": "fimH", "sequence": CDS, "selected_sequence": CDS,
     "features": [{"type": "CDS", "label": "fimH", "start": 0, "end": len(CDS), "strand": 1}]},
    {"name": "fimH", "sequence": CDS, "selected_sequence": CDS, "dbxrefs": 5,
     "features": [{"type": "CDS", "label": "fimH", "start": 0, "end": len(CDS), "strand": 1}]},
])
def test_a_protein_coding_insert_is_never_flagged_as_rna(legacy):
    _, _, detection = screen(CDS, legacy)
    assert detection["is_rna_like"] is False


def test_the_workbench_delegates_to_the_service_and_surfaces_the_note():
    from pathlib import Path
    workbench = (Path(__file__).resolve().parents[1] / "cloneone" / "ui" / "workbench.py").read_text(
        encoding="utf-8"
    )
    assert "guardrail_document_from_record" in workbench
    # The silent fallback must not come back.
    assert "except Exception:\n            pass" not in workbench
    assert "st.warning(note)" in workbench
