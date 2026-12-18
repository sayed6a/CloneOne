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
    (library.root / folder / "albumin.fasta").write_text(f">albumin\n{ALBUMIN}\n", encoding="utf-8")
    (library.root / folder / "signal.fasta").write_text(f">signal_cds\n{CDS}\n", encoding="utf-8")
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
    record = library.index.by_path("Sequence Library/P/Proteins/signal.fasta")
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


def test_the_solubility_call_is_shown_with_its_terms(screen, qtbot):
    from cloneone.services.protein_solubility import wilkinson_harrison

    _run(screen, qtbot)
    expected = wilkinson_harrison(ALBUMIN)
    rows = [screen.solubility_table.row_at(i) for i in range(screen.solubility_table.row_count())]
    assert rows == expected.rows()
    assert screen.indicators_table.row_count() == 9


def test_both_screens_make_the_same_solubility_call(protein_item, library, qtbot):
    from cloneone.services.protein_solubility import wilkinson_harrison

    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "protein-analysis"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = protein_item.item_id
    app.run()
    app.button(key="run_protein_analysis_v2180").click().run()
    assert not app.exception
    expected = wilkinson_harrison(ALBUMIN)
    web_text = " ".join(str(element.value) for element in app.markdown)
    assert expected.prediction in web_text
    assert f"{expected.canonical_variable:.2f}" in web_text

    screen = ProteinAnalysisScreen(library, item_id=protein_item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    native_rows = [
        screen.solubility_table.row_at(i) for i in range(screen.solubility_table.row_count())
    ]
    assert native_rows == expected.rows()


def test_the_aggregation_profile_is_shown_with_its_hot_spots(screen, qtbot):
    from cloneone.services.protein_aggregation import aggrescan

    _run(screen, qtbot)
    expected = aggrescan(ALBUMIN)
    assert len(screen.aggregation_chart.points()) == len(expected.a4v)
    rows = [screen.hot_spot_table.row_at(i) for i in range(screen.hot_spot_table.row_count())]
    assert rows == expected.hot_spot_rows()
    summary = [
        screen.aggregation_summary.row_at(i) for i in range(screen.aggregation_summary.row_count())
    ]
    assert summary == expected.summary_rows()


def test_the_solubility_index_is_shown_with_its_probability(screen, qtbot):
    from cloneone.services.protein_solubility import solubility_weighted_index

    _run(screen, qtbot)
    expected = solubility_weighted_index(ALBUMIN)
    rows = [screen.swi_table.row_at(i) for i in range(screen.swi_table.row_count())]
    assert rows == expected.rows()


def test_netsolp_and_solart_results_can_be_imported_as_evidence():
    from cloneone.services.scientific_evidence import METHODS

    assert {"NetSolP", "SOLart", "Protein-Sol", "AGGRESCAN3D"} <= METHODS


def test_the_screen_opens_with_only_its_main_results(screen, qtbot):
    _run(screen, qtbot)
    assert screen.shown_sections() == ["Solubility on overexpression in E. coli"]
    for title in (
        "Amino-acid composition",
        "Atomic composition",
        "Aggregation profile (AGGRESCAN)",
        "Identity, motifs and expression liabilities",
    ):
        assert not screen.section_tick(title).isChecked(), title
    # The physicochemical table is the main result and is not behind a tick.
    assert screen.properties_table.row_count() > 0
    assert screen.properties_table.isVisibleTo(screen)


def test_ticking_a_section_shows_it(screen, qtbot):
    _run(screen, qtbot)
    tick = screen.section_tick("Aggregation profile (AGGRESCAN)")
    body = screen.hot_spot_table.parentWidget()
    assert not body.isVisibleTo(screen)
    tick.setChecked(True)
    assert body.isVisibleTo(screen)
    assert "Aggregation profile (AGGRESCAN)" in screen.shown_sections()
    tick.setChecked(False)
    assert not body.isVisibleTo(screen)


def test_running_again_starts_from_the_same_tidy_view(screen, qtbot):
    _run(screen, qtbot)
    screen.section_tick("Amino-acid composition").setChecked(True)
    _run(screen, qtbot)
    assert screen.shown_sections() == ["Solubility on overexpression in E. coli"]
