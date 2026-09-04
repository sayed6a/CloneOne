import csv
import io
from pathlib import Path

import pytest
from PIL import Image
from reportlab.pdfgen import canvas
from streamlit.testing.v1 import AppTest

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.public_tools import (
    basic_tool_groups,
    canonical_basic_tool_label,
)
from cloneone.services import export_branding
from cloneone.services.translation import (
    methionine_to_stop_segments,
    six_frame_translation_csv,
    six_frame_translation_result,
)
from cloneone.ui.showcase import _stable_key
from cloneone.ui.translate import _protein_frame_html

ROOT = Path(__file__).resolve().parents[1]


def _dna_document(sequence: str = "ATGAAATAAATGCCCTAG") -> SequenceDocument:
    return SequenceDocument(
        name="translation_fixture",
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(method="test"),
    )


def _fixed_metadata(*, tool: str = "") -> dict[str, str]:
    return {
        "application": "CloneOne",
        "version": "2.18.1",
        "downloaded_at_utc": "2026-09-03T10:11:12Z",
        "tool": tool or "CloneOne",
    }


def test_translate_highlights_only_complete_non_overlapping_m_to_stop_segments():
    protein = "AAMK*QQMPEP*VVMTAIL"

    assert methionine_to_stop_segments(protein) == [(2, 5), (7, 12)]
    html = _protein_frame_html(protein)

    assert html.count("<mark") == 2
    assert "background:#DDEEFF" in html
    assert "color:#111111" in html
    assert ">MK*</mark>" in html
    assert ">MPEP*</mark>" in html
    assert "MTAIL</mark>" not in html


def test_translate_all_frames_csv_has_six_unchanged_sequences():
    document = _dna_document()
    envelope = six_frame_translation_result(document, genetic_code=11)
    rows = list(csv.DictReader(io.StringIO(six_frame_translation_csv(document, envelope))))

    assert [row["Frame"] for row in rows] == ["+1", "+2", "+3", "-1", "-2", "-3"]
    expected = {
        str(frame["frame"]): str(frame["protein_sequence"])
        for frame in envelope.results["six_frames"]
    }
    assert len(rows) == 6
    assert {row["Frame"]: row["Protein sequence (one-letter; *=stop)"] for row in rows} == expected


def test_basic_tool_groups_and_legacy_protein_label_have_one_canonical_source():
    groups = basic_tool_groups()

    assert [heading for heading, _ in groups] == [
        "Sequence Analysis",
        "Primer and Mapping",
        "Molecular Design",
    ]
    labels = [tool.display_name for _, tools in groups for tool in tools]
    assert "Protein Sequence Analysis" in labels
    assert "Protein Analysis" not in labels
    assert canonical_basic_tool_label("Protein Analysis") == "Protein Sequence Analysis"


def test_tools_page_and_basic_sidebar_render_the_same_three_groups():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    values = [str(item.value) for item in app.markdown]
    assert all(
        f"#### {heading}" in values
        for heading in ("Sequence Analysis", "Primer and Mapping", "Molecular Design")
    )

    label = "Protein Sequence Analysis"
    app.button(key=f"showcase_basic_{_stable_key(label)}_v2160").click().run(timeout=30)

    assert not app.exception
    assert app.subheader[0].value == label
    values = [str(item.value) for item in app.markdown]
    assert all(
        f"**{heading}**" in values
        for heading in ("Sequence Analysis", "Primer and Mapping", "Molecular Design")
    )


def test_csv_and_png_exports_show_version_and_download_date(monkeypatch):
    monkeypatch.setattr(export_branding, "export_metadata", _fixed_metadata)

    branded_csv = export_branding.brand_text_export(
        "Frame,Protein\n+1,MK*\n",
        file_name="six_frames.csv",
        mime="text/csv",
        tool="Translate",
    )
    assert branded_csv.splitlines()[:3] == [
        "# CloneOne",
        "# Version: 2.18.1 | Downloaded: 2026-09-03 UTC | Tool: Translate",
        "Frame,Protein",
    ]

    source = io.BytesIO()
    Image.new("RGB", (320, 120), "white").save(source, format="PNG", dpi=(600, 600))
    branded_png = export_branding.brand_png(
        source.getvalue(),
        file_name="map.png",
        tool="Restriction Map",
        dpi=600,
    )
    with Image.open(io.BytesIO(branded_png)) as image:
        assert image.width >= 320
        assert image.height > 120
        assert image.info["CloneOne-Version"] == "2.18.1"
        assert image.info["CloneOne-Download-Date-UTC"] == "2026-09-03T10:11:12Z"
        assert len(image.crop((0, 120, image.width, image.height)).getcolors(1_000_000)) > 1


def test_pdf_export_has_reserved_logo_header_with_visible_provenance(monkeypatch):
    pypdf = pytest.importorskip("pypdf")
    monkeypatch.setattr(export_branding, "export_metadata", _fixed_metadata)
    source = io.BytesIO()
    report = canvas.Canvas(source, pagesize=(300, 200))
    report.drawString(20, 100, "Original report content")
    report.save()

    branded = export_branding.brand_pdf(source.getvalue(), tool="Protein Sequence Analysis")
    reader = pypdf.PdfReader(io.BytesIO(branded))
    page = reader.pages[0]
    text = page.extract_text()

    assert len(reader.pages) == 1
    assert float(page.mediabox.height) == 242.0
    assert "Original report content" in text
    assert "CloneOne v2.18.1" in text
    assert "Downloaded: 2026-09-03 UTC" in text
    assert "/XObject" in page["/Resources"]
