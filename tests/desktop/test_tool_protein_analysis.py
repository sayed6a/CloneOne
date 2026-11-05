"""Protein Sequence Analysis as a native screen, against the web page."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.protein_analysis import ProteinAnalysisScreen
from cloneone.services.protein_analysis import (
    atomic_rows,
    calculate_protein_properties,
    property_rows,
)

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
ALBUMIN = (
    "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVKLVNEVTEFAK"
    "TCVADESAENCDKSLHTLFGDKLCTVATLRETYGEMADCCAKQEPERNECFLQHKDDNPNLPRLVRPEVDVMCTAF"
)
CDS = "ATGAAATGGGTTACCTTTATTAGCCTGCTGTTTCTGTTTAGCAGCGCGTATAGCCGCTAA"


@pytest.fixture
def protein_item(library, monkeypatch):
    project = library.create_project("P")
    folder = library.create_folder(project, "Proteins")
    (library.root / folder / "albumin.fasta").write_text(f">albumin\n{ALBUMIN}\n")
    (library.root / folder / "signal.fasta").write_text(f">signal_cds\n{CDS}\n")
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    return library.index.by_path(f"{folder}/albumin.fasta")


@pytest.fixture
def screen(qtbot, library, protein_item):
    widget = ProteinAnalysisScreen(library, item_id=protein_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=60000):
        screen.run_bar.button.click()


def test_a_protein_item_is_used_as_it_is(screen):
    assert screen.protein.sequence == ALBUMIN
    assert not screen.translation_group.isVisibleTo(screen)
    assert dict(screen.protein_metrics.pairs())["Amino acids"] == f"{len(ALBUMIN):,}"
    assert screen.protein_box.text() == ALBUMIN


def test_it_waits_for_a_resolved_host(screen):
    screen.host_selector.host_box.setCurrentIndex(screen.host_selector.host_box.count() - 1)
    assert not screen.run_bar.button.isEnabled()
    assert "host" in screen.run_bar.status_label.text()
    screen.host_selector.host_box.setCurrentIndex(0)
    assert screen.run_bar.button.isEnabled()


def test_the_properties_are_the_services_properties(screen, qtbot):
    _run(screen, qtbot)
    expected = property_rows(
        calculate_protein_properties(ALBUMIN, half_life_context=screen.half_life.currentText())
    )
    rows = [screen.properties_table.row_at(i) for i in range(screen.properties_table.row_count())]
    assert rows == expected
    assert screen.composition_table.row_count() > 0
    assert screen.atomic_table.row_count() == len(atomic_rows(screen.result["properties"]))


def test_the_expression_profile_is_shown(screen, qtbot):
    _run(screen, qtbot)
    profile = screen.result["profile"]
    assert screen.hosts_table.row_count() == len(profile["host_comparison"])
    assert screen.localization_table.row_count() == len(profile["localization_candidates"])
    if profile.get("hydropathy"):
        assert len(screen.hydropathy.points()) == len(profile["hydropathy"])


def test_the_pdf_report_is_the_services_report(screen, qtbot):
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save protein sequence analysis report as PDF to library").click()
    assert saved[0].mime == "application/pdf"
    assert saved[0].file_name == "albumin_protein_analysis.pdf"
    assert saved[0].data[:4] == b"%PDF"


def test_a_nucleotide_item_is_translated_with_the_same_service(qtbot, library, protein_item):
    record = library.index.by_path("P/Proteins/signal.fasta")
    widget = ProteinAnalysisScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert widget.translation_group.isVisibleTo(widget)
    assert widget.protein is not None
    assert widget.protein.sequence.startswith("MKWVTFISLLFLFSSAYSR")
    assert "Translation table" in widget.translation_note.text()


def test_the_native_properties_match_the_web_page(protein_item, library, qtbot):
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "protein-analysis"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = protein_item.item_id
    app.run()
    assert not app.exception
    app.button(key="run_protein_analysis_v2180").click().run()
    assert not app.exception
    web_result = app.session_state["protein_analysis_result_v2180"]

    screen = ProteinAnalysisScreen(library, item_id=protein_item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    assert property_rows(screen.result["properties"]) == property_rows(web_result)
    assert screen.result["properties"]["molecular_weight_kda"] == web_result["molecular_weight_kda"]


def test_the_visible_sections_are_numbered_in_order(screen):
    from cloneone.desktop.tools.widgets import FormGroup

    titles = [
        group.title_label.text()
        for group in screen.settings_area.findChildren(FormGroup)
        if group.isVisibleTo(screen)
    ]
    numbers = [title.split(" ", 1)[0] for title in titles if title[0].isdigit()]
    assert numbers == [str(n) for n in range(2, 2 + len(numbers))]
