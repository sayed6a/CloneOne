from dataclasses import asdict

from cloneone.core.contracts import EvidenceKind, SequenceDocument
from cloneone.legacy.expression_tools import protein_properties
from cloneone.legacy.final_review_tools import six_frame_translations
from cloneone.legacy.primer_tools import primer_metrics
from cloneone.legacy.restriction_tools import commercial_site_scan
from cloneone.legacy.visualization import linear_map_svg, plasmid_svg
from cloneone.services.compatibility import (
    primer_metrics_result,
    protein_properties_result,
    restriction_scan_result,
    sequence_map_result,
    six_frame_translation_result,
)


def _document():
    return SequenceDocument(
        name="demo",
        sequence="ATGGAATTCCCGTAA",
        topology="circular",
        features=[{"type": "CDS", "start": 0, "end": 15, "strand": 1, "label": "demo"}],
    )


def test_translation_adapter_matches_legacy_engine_exactly():
    document = _document()
    envelope = six_frame_translation_result(document)
    assert envelope.results["translations"] == six_frame_translations(document.sequence)
    assert envelope.evidence[0].kind is EvidenceKind.DIRECT_CALCULATION


def test_protein_properties_adapter_matches_legacy_engine_exactly():
    protein = "MKWVTFISLLFLFSSAYS"
    envelope = protein_properties_result(protein, input_id="protein-1")
    assert envelope.results["properties"] == protein_properties(protein)
    assert envelope.input_ids == ["protein-1"]


def test_primer_metrics_adapter_matches_legacy_engine_exactly():
    full = "GGATCCATGAAACCCGGGTTT"
    annealing = "ATGAAACCCGGGTTT"
    overlap = "GGATCC"
    envelope = primer_metrics_result(full, annealing, overlap)
    assert envelope.results["metrics"] == asdict(primer_metrics(full, annealing, overlap))


def test_restriction_adapter_matches_legacy_engine_and_topology():
    document = _document()
    envelope = restriction_scan_result(document)
    assert envelope.settings["circular"] is True
    assert envelope.results["sites"] == commercial_site_scan(document.sequence, circular=True)


def test_sequence_map_adapter_matches_existing_renderers():
    document = _document()
    envelope = sequence_map_result(document)
    assert envelope.results["circular_svg"] == plasmid_svg(
        document.length,
        features=document.features,
        title=document.name,
    )
    assert envelope.results["linear_svg"] == linear_map_svg(
        document.length,
        features=document.features,
    )
