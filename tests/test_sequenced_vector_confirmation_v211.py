from io import BytesIO
from zipfile import ZipFile

from cloneone.legacy.alignment_tools import compare_sequences
from cloneone.legacy.verification_export_tools import (
    ReferenceRegions,
    alignment_text,
    build_confirmation_zip,
    comparison_region_summary,
    comparison_visual_image,
    identify_reference_regions,
    image_bytes,
    line_alignment_pdf,
    orient_query_by_backbone,
)


def test_reference_regions_prioritize_ligation_junctions():
    seq = "A" * 40 + "ATG" + "C" * 24 + "TAA" + "G" * 50
    regions = identify_reference_regions(
        seq,
        features=[{"type": "CDS", "start": 0, "end": 20, "label": "marker"}],
        metadata={"goi_name": "fliC"},
        left_junction=40,
        right_junction=70,
    )
    assert regions.goi_name == "fliC"
    assert regions.goi_start == 40
    assert regions.goi_end == 70
    assert "ligation" in regions.source.lower()


def test_circular_assembly_is_oriented_from_backbone_before_whole_alignment():
    reference = "ACGT" * 35 + "GATTACA" * 12 + "TGCA" * 30
    regions = ReferenceRegions("GOI", 140, 224, "test")
    # Same circular molecule with arbitrary start coordinate.
    query = reference[73:] + reference[:73]
    oriented = orient_query_by_backbone(reference, query, regions, k=21)
    assert oriented["sequence"] == reference
    assert oriented["comparison"].identity == 100.0
    assert oriented["rotation"] != 0


def test_region_summary_reports_backbone_goi_then_whole_vector():
    reference = "A" * 60 + "C" * 30 + "G" * 60
    query = reference[:70] + "T" + reference[71:]
    regions = ReferenceRegions("fliC", 60, 90, "test")
    result = compare_sequences(reference, query)
    rows = comparison_region_summary(result, regions)
    assert [r["Region"] for r in rows] == ["Vector backbone", "fliC", "Whole cloned vector"]
    assert rows[1]["Substitutions"] == 1
    assert rows[0]["Substitutions"] == 0


def test_alignment_exports_include_named_line_by_line_sequences_and_images():
    reference = "ACGT" * 40
    query = reference[:80] + "T" + reference[81:]
    result = compare_sequences(reference, query)
    regions = ReferenceRegions("fliC", 40, 100, "test")
    text = alignment_text(result, "Expected_vector", "Sequenced_vector", width=48)
    assert "Expected_vector" in text
    assert "Sequenced_vector" in text
    image = comparison_visual_image(len(reference), result, regions, "Expected_vector", "Sequenced_vector", dpi=300)
    assert image_bytes(image, "PNG", 300).startswith(b"\x89PNG")
    assert image_bytes(image, "TIFF", 300)[:2] in {b"II", b"MM"}
    pdf = line_alignment_pdf(result, "Expected_vector", "Sequenced_vector", comparison_region_summary(result, regions), {"source": "test"})
    assert pdf.startswith(b"%PDF")


def test_confirmation_zip_contains_visual_alignment_summary_and_metadata():
    reference = "ACGT" * 45
    query = reference
    result = compare_sequences(reference, query)
    regions = ReferenceRegions("fliC", 40, 100, "test")
    payload = build_confirmation_zip(
        reference,
        query,
        result,
        regions,
        "Expected_vector",
        "Sequenced_vector",
        {"orientation": "forward"},
        dpi=300,
    )
    with ZipFile(BytesIO(payload)) as z:
        names = set(z.namelist())
    assert {
        "sequenced_vector_visual.png",
        "sequenced_vector_visual.pdf",
        "line_by_line_alignment.pdf",
        "confirmation_summary.csv",
        "variants.csv",
        "metadata.json",
        "expected_annotated_reference.fasta",
        "sequenced_vector.fasta",
    }.issubset(names)


def test_workbench_renames_verification_and_adds_whole_plasmid_upload_and_zip():
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    source = (root / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert 'TAB_VERIFICATION="Sequenced Construct Validation"' in source
    assert '"Upload your sequence file"' in source
    assert 'assembly_upload_v211' in source
    assert 'Paste your DNA sequence here...' in source
    assert 'Backbone → GOI → whole-vector confirmation' in source
    assert '"Download complete Sequenced Construct Validation (.zip)"' in source
    assert 'st.markdown("### Workflow navigation")' not in source
