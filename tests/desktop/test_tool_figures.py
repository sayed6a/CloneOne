"""Restriction Sites and Plasmid Map as native screens, against the web pages."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.plasmid_map import PlasmidMapScreen
from cloneone.desktop.tools.restriction_sites import RestrictionSitesScreen
from cloneone.services.plasmid_mapping import (
    feature_editor_rows,
    genbank_export,
    normalise_features,
)
from cloneone.services.restriction_mapping import (
    available_enzymes,
    enzyme_display_rows,
    enzyme_rows_csv,
    scan_restriction_sites,
)

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
# A short vector with an EcoRI site, a KanR-like CDS and an MCS, so both tools have something real.
PLASMID = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GAATTCGCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTG"
    "AAACATGGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCG"
    "ACCATCAAGCATTTTATCCGTACTCCTGATGATGCATGGTTACTCACCACTGCGATCCCCGGCAAAACAGCATTCCAGGTATTA"
)


@pytest.fixture
def item(library, write_genbank, monkeypatch):
    project = library.create_project("P")
    folder = library.create_folder(project, "Plasmids")
    write_genbank(
        library.root / folder / "pTest.gb",
        PLASMID,
        topology="circular",
        features=(("CDS", 0, 120, 1, "KanR"), ("misc_feature", 150, 200, 1, "MCS")),
    )
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    return library.index.by_path(f"{folder}/pTest.gb")


def _run(screen, qtbot, timeout=60000):
    with qtbot.waitSignal(screen.runFinished, timeout=timeout):
        screen.run_bar.button.click()


# -- Find Restriction Sites & Map -------------------------------------------


def test_the_enzyme_presets_match_the_service(qtbot, library, item):
    screen = RestrictionSitesScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    assert screen.available_enzymes() == available_enzymes(None, popular_only=True)
    screen.source_buttons["All commercial enzymes"].setChecked(True)
    assert screen.available_enzymes() == available_enzymes(None, popular_only=False)
    screen.end_type.setCurrentIndex(1)  # blunt ends
    assert screen.available_enzymes() == available_enzymes("blunt", popular_only=False)


def test_a_circular_record_starts_circular_and_named(qtbot, library, item):
    screen = RestrictionSitesScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    assert screen.circular.isChecked()
    assert screen.map_name.text() == "pTest"


def test_the_site_tables_and_map_match_the_service(qtbot, library, item):
    screen = RestrictionSitesScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    expected = scan_restriction_sites(
        screen.document, screen.selected_enzymes(), topology="circular"
    )
    rows = expected.results["enzyme_rows"]
    cutters = [screen.cutters_table.row_at(i) for i in range(screen.cutters_table.row_count())]
    assert cutters == enzyme_display_rows([row for row in rows if row["count"]])
    assert screen.non_cutters_table.row_count() == len([r for r in rows if not r["count"]])
    assert dict(screen.metrics.pairs())["Cut sites"] == f"{expected.results['counts']['sites']:,}"
    assert screen.map_view.data()[:4] == b"\x89PNG"


def test_the_enzyme_csv_is_the_web_csv(qtbot, library, item):
    screen = RestrictionSitesScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save enzyme site table as CSV to library").click()
    expected = enzyme_rows_csv(screen.result["envelope"].results["enzyme_rows"])
    assert saved[0].data.decode() == expected
    assert saved[0].file_name == "pTest_restriction_enzymes.csv"


def test_a_digest_lists_its_fragments_and_can_be_saved(qtbot, library, item):
    screen = RestrictionSitesScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    if screen.digest_box.count() == 0:
        pytest.skip("no cutter in this preset for this sequence")
    screen.digest_button.click()
    assert screen.digest is not None
    assert screen.digest_table.row_count() == screen.digest.results["fragment_count"]
    assert "Save fragments as CSV to library" in [b.text() for b in screen.save_buttons()]


# -- Illustrate Plasmid/Vector ----------------------------------------------


def test_the_feature_editor_starts_from_the_records_features(qtbot, library, item):
    screen = PlasmidMapScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    expected = feature_editor_rows(normalise_features(screen.document))
    assert screen.feature_table.rows() == expected
    assert screen.circular.isChecked()
    assert "Source annotation metadata is present" in screen.annotation_note.text()


def test_a_record_with_no_feature_says_so_instead_of_an_empty_grid(qtbot, library):
    """An empty editor held 180 px of blank cells and an unusable button."""

    project = library.create_project("Plain")
    folder = library.create_folder(project, "DNA")
    plain = library.new_sequence(folder, "plain", PLASMID[:400])
    screen = PlasmidMapScreen(library, item_id=plain.item_id)
    qtbot.addWidget(screen)
    screen.show()
    qtbot.wait(1)
    assert screen.feature_table.rows() == []
    assert not screen.feature_table.table.isVisible()
    assert not screen.apply_button.isVisible()
    assert "no feature" in screen.editor_note.text()


def test_editing_a_feature_name_changes_the_drawn_map(qtbot, library, item):
    screen = PlasmidMapScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    screen.feature_table.set_cell(0, "Name", "KanR renamed")
    screen.apply_button.click()
    assert screen.features[0]["label"] == "KanR renamed"
    _run(screen, qtbot)
    assert "KanR renamed" in screen.figure.svg()


def test_the_map_is_drawn_and_both_files_can_be_saved(qtbot, library, item):
    screen = PlasmidMapScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    assert screen.figure.svg().lstrip().startswith("<")
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save plasmid map as PNG to library").click()
    screen.save_button("Save annotated plasmid map as GenBank to library").click()
    assert saved[0].data[:4] == b"\x89PNG"
    assert saved[0].file_name.endswith("_circular_300dpi.png")
    assert saved[1].data.decode() == genbank_export(
        screen.document, screen.features, name="pTest", topology="circular"
    )


def test_the_png_resolution_choice_is_used(qtbot, library, item):
    screen = PlasmidMapScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    screen.dpi_600.setChecked(True)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save plasmid map as PNG to library").click()
    assert saved[0].file_name.endswith("_600dpi.png")


def test_chosen_enzymes_are_drawn_on_the_map(qtbot, library, item):
    screen = PlasmidMapScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    match = screen.enzyme_list.findItems("EcoRI", Qt_MatchFlag())
    if not match:
        pytest.skip("EcoRI is not in the popular preset")
    match[0].setSelected(True)
    screen.mcs_only.setChecked(False)
    _run(screen, qtbot)
    assert screen.result["overlay"]
    assert "EcoRI" in screen.figure.svg()


def Qt_MatchFlag():
    from PySide6.QtCore import Qt

    return Qt.MatchFlag.MatchExactly


def test_the_enzyme_list_and_its_label_appear_together(qtbot, library, item):
    screen = RestrictionSitesScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    assert not screen.enzyme_list.isVisibleTo(screen)
    assert not screen.enzyme_row_label.isVisibleTo(screen)
    assert "available in this preset" in screen.enzyme_caption.text()
    screen.source_buttons["Choose enzymes"].setChecked(True)
    assert screen.enzyme_list.isVisibleTo(screen)
    assert screen.enzyme_row_label.isVisibleTo(screen)
    assert len(screen.selected_enzymes()) == 8  # the web page's default


# -- parity with the Streamlit pages ----------------------------------------


def _web(route: str, item_id: str) -> AppTest:
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = route
    app.query_params["token"] = TOKEN
    app.query_params["item"] = item_id
    app.run()
    assert not app.exception
    return app


def test_both_restriction_screens_find_the_same_sites(qtbot, library, item):
    web = _web("restriction-sites", item.item_id)
    web.button(key="run_restriction_mapper_v2141").click().run()
    assert not web.exception
    web_envelope = web.session_state["restriction_mapper_result_v2141"]

    screen = RestrictionSitesScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    native_rows = screen.result["envelope"].results["enzyme_rows"]
    assert native_rows == web_envelope.results["enzyme_rows"]
    assert screen.result["envelope"].results["counts"] == web_envelope.results["counts"]

    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save enzyme site table as CSV to library").click()
    assert saved[0].data.decode() == enzyme_rows_csv(web_envelope.results["enzyme_rows"])


def test_both_plasmid_screens_draw_the_same_map(qtbot, library, item):
    from cloneone.services.plasmid_mapping import map_svg

    web = _web("plasmid-map", item.item_id)
    web_features = web.session_state["plasmid_mapper_features_v2141"]

    screen = PlasmidMapScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    assert screen.features == web_features
    assert screen.figure.svg() == map_svg(
        screen.document, screen.result["drawn"], topology="circular", title="pTest"
    )
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save annotated plasmid map as GenBank to library").click()
    assert saved[0].data.decode() == genbank_export(
        screen.document, web_features, name="pTest", topology="circular"
    )
