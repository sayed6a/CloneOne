import time

import pytest

from cloneone.core.contracts import SequenceDocument
from cloneone.desktop import item_reader
from cloneone.desktop.map_view import MapView
from cloneone.desktop.viewer import ViewerTabs
from cloneone.legacy import ab1_tools

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


@pytest.fixture
def folder(library):
    project = library.create_project("P")
    return library.create_folder(project, "Inserts")


@pytest.fixture
def viewer(qtbot, library):
    widget = ViewerTabs(library)
    qtbot.addWidget(widget)
    widget.resize(900, 500)
    return widget


def _show(qtbot, viewer, item_id):
    viewer.show_item(item_id)
    qtbot.waitUntil(lambda: viewer.loaded_item_id == item_id, timeout=5000)


def test_tabs_for_dna_and_trace(qtbot, viewer, library, folder, monkeypatch):
    dna = library.new_sequence(folder, "EGFP", EGFP)
    _show(qtbot, viewer, dna.item_id)
    assert viewer.tab_labels() == ["Map", "Sequence", "Features", "History"]

    trace_path = library.root / folder / "read.ab1"
    trace_path.write_bytes(b"ABIF")
    record = ab1_tools.AB1Record(
        name="read.ab1",
        sequence="ACGTACGT",
        qualities=[30] * 8,
        peak_locations=[6, 18, 30, 42, 54, 66, 78, 90],
        traces={base: [0, 10, 50, 10, 0] * 20 for base in "ACGT"},
        channel_order="GATC",
        source_tags={},
    )
    monkeypatch.setattr(ab1_tools, "parse_ab1_bytes", lambda raw, name: record)
    library.scan()
    trace = library.index.by_path(f"{folder}/read.ab1")
    _show(qtbot, viewer, trace.item_id)
    assert viewer.tab_labels() == ["Trace", "Base calls", "Features", "History"]
    assert not viewer.trace_view.grab().isNull()


def test_map_paints_circular_and_linear_offscreen(qtbot):
    view = MapView()
    qtbot.addWidget(view)
    view.resize(700, 420)
    features = [
        {"type": "CDS", "start": 10, "end": 700, "strand": -1, "label": "EGFP", "parts": []},
        {"type": "CDS", "start": 900, "end": 1700, "strand": 1, "label": "KanR", "parts": []},
    ]
    for topology in ("circular", "linear"):
        view.set_document(
            SequenceDocument(name="p", sequence="A" * 2000, topology=topology, features=features)
        )
        assert view.mode == topology
        assert not view.grab().isNull()


def test_error_item_shows_reason(qtbot, viewer, library, folder):
    (library.root / folder / "broken.gb").write_text("LOCUS nonsense\n", encoding="utf-8")
    library.scan()
    record = library.index.by_path(f"{folder}/broken.gb")
    _show(qtbot, viewer, record.item_id)
    assert viewer.message_label.isVisibleTo(viewer)
    assert "no sequence record" in viewer.message_label.text()


def test_reading_happens_off_the_ui_thread(qtbot, viewer, library, folder, monkeypatch):
    record = library.new_sequence(folder, "EGFP", EGFP)
    original = item_reader.read_item

    def slow(path):
        time.sleep(0.4)
        return original(path)

    monkeypatch.setattr(item_reader, "read_item", slow)
    start = time.perf_counter()
    viewer.show_item(record.item_id)
    assert time.perf_counter() - start < 0.2
    qtbot.waitUntil(lambda: viewer.loaded_item_id == record.item_id, timeout=5000)


def test_record_picker_only_for_multi_record(qtbot, viewer, library, folder):
    single = library.new_sequence(folder, "one", EGFP)
    multi = library.new_sequence(folder, "three", ">a\nATGCATGC\n>b\nGGCCGGCC\n>c\nTTAATTAA")
    _show(qtbot, viewer, single.item_id)
    assert not viewer.record_picker.isVisibleTo(viewer)
    _show(qtbot, viewer, multi.item_id)
    assert viewer.record_picker.isVisibleTo(viewer)
    assert viewer.record_picker.count() == 3


def test_features_table_shows_one_based_coordinates(qtbot, viewer, library, folder, write_genbank):
    write_genbank(
        library.root / folder / "pX.gb",
        "ATGC" * 100,
        topology="circular",
        features=[("CDS", 0, 30, -1, "KanR")],
    )
    library.scan()
    record = library.index.by_path(f"{folder}/pX.gb")
    _show(qtbot, viewer, record.item_id)
    table = viewer.features_table
    row = [table.item(0, column).text() for column in range(table.columnCount())]
    assert row == ["KanR", "CDS", "1", "30", "−", "30 bp"]


def test_history_tab_lists_entries(qtbot, viewer, library, folder):
    record = library.new_sequence(folder, "EGFP", EGFP)
    library.rename_item(record.item_id, "EGFP CDS")
    _show(qtbot, viewer, record.item_id)
    texts = [
        viewer.history_table.item(row, 1).text() for row in range(viewer.history_table.rowCount())
    ]
    assert texts == ["Created as a new sequence", "Renamed from EGFP"]


def test_show_item_records_opened(qtbot, viewer, library, folder):
    record = library.new_sequence(folder, "EGFP", EGFP)
    _show(qtbot, viewer, record.item_id)
    opened = library.index._query("SELECT item_id FROM opened")
    assert opened == [(record.item_id,)]


def test_attachment_offers_open_in_default_app(qtbot, viewer, library, folder, monkeypatch):
    (library.root / folder / "map.png").write_bytes(b"\x89PNG")
    library.scan()
    record = library.index.by_path(f"{folder}/map.png")
    opened = []
    monkeypatch.setattr("cloneone.desktop.viewer.QDesktopServices.openUrl", opened.append)
    _show(qtbot, viewer, record.item_id)
    assert viewer.tab_labels() == ["File", "History"]
    viewer.open_button.click()
    assert opened and opened[0].toLocalFile().endswith("map.png")


def test_linear_map_grows_with_lanes(qtbot):
    view = MapView()
    qtbot.addWidget(view)
    view.resize(700, 300)
    features = [
        {"type": "CDS", "start": i, "end": 1500 + i, "strand": 1, "label": f"gene {i}", "parts": []}
        for i in range(12)
    ]
    view.set_document(SequenceDocument(name="g", sequence="A" * 2000, features=features))
    assert view.required_height() == 72 + 12 * 40
    assert view.minimumHeight() == view.required_height()


def test_sequence_tab_formats_lines(qtbot, viewer, library, folder):
    record = library.new_sequence(folder, "EGFP", EGFP)
    _show(qtbot, viewer, record.item_id)
    assert viewer.sequence_view.visible_lines()[0].startswith("        1  ATGGTGAGCA")


def test_the_sequence_tab_copies_the_bases(qtbot, viewer, library, folder):
    """The painted letters cannot be selected, so a key puts them on the clipboard."""

    from PySide6.QtGui import QGuiApplication

    record = library.new_sequence(folder, "EGFP", EGFP)
    _show(qtbot, viewer, record.item_id)
    panel = viewer.sequence_view
    assert panel.copy_button.isEnabled()
    panel.copy_button.click()
    # The bases alone: no positions and no block gaps to strip out again.
    assert QGuiApplication.clipboard().text() == EGFP
    assert "84 bases copied" in panel.message.text()


def test_the_sequence_tab_offers_the_bases_as_selectable_text(qtbot, viewer, library, folder):
    record = library.new_sequence(folder, "EGFP", EGFP)
    _show(qtbot, viewer, record.item_id)
    panel = viewer.sequence_view
    assert not panel.showing_text()
    panel.select_button.setChecked(True)
    assert panel.showing_text()
    assert panel.text.isReadOnly()
    # The same numbered lines, all of them, not only the ones on screen.
    assert panel.text.toPlainText().splitlines() == panel.numbered_lines()
    assert panel.text.toPlainText().startswith("        1  ATGGTGAGCA")
    panel.select_button.setChecked(False)
    assert not panel.showing_text()


def test_another_item_puts_the_selectable_text_away_again(qtbot, viewer, library, folder):
    """Each record opens on the painted view, holding no other record's text."""

    first = library.new_sequence(folder, "EGFP", EGFP)
    second = library.new_sequence(folder, "Short", "ACGTACGTAC")
    _show(qtbot, viewer, first.item_id)
    viewer.sequence_view.select_button.setChecked(True)
    _show(qtbot, viewer, second.item_id)
    panel = viewer.sequence_view
    assert not panel.showing_text()
    panel.select_button.setChecked(True)
    assert panel.text.toPlainText() == "        1  ACGTACGTAC"


# -- the shape of a map is a way of looking, not a property of the record --


def _plasmid(topology="circular"):
    return SequenceDocument(
        name="p",
        sequence="A" * 2000,
        topology=topology,
        features=[{"type": "CDS", "start": 10, "end": 700, "strand": 1, "label": "EGFP"}],
    )


def test_a_circular_record_can_be_drawn_as_a_line_and_back(qtbot):
    """A region of a plasmid reads better as a line; the record is unchanged."""

    view = MapView()
    qtbot.addWidget(view)
    view.resize(700, 420)
    document = _plasmid("circular")
    view.set_document(document)
    assert view.mode == "circular"

    view.set_mode("linear")
    assert view.mode == "linear"
    assert not view.grab().isNull()
    assert document.topology == "circular", "the drawing changed, not the record"

    view.set_mode("circular")
    assert view.mode == "circular"
    # An empty choice hands the decision back to the record.
    view.set_mode("")
    assert view.mode == "circular"


def test_a_linear_record_can_be_drawn_as_a_ring(qtbot):
    view = MapView()
    qtbot.addWidget(view)
    view.resize(700, 420)
    view.set_document(_plasmid("linear"))
    assert view.mode == "linear"
    view.set_mode("circular")
    assert view.mode == "circular"
    assert not view.grab().isNull()


def test_a_chosen_shape_survives_the_next_record(qtbot):
    """Someone comparing records should not have to re-choose for each one."""

    view = MapView()
    qtbot.addWidget(view)
    view.set_mode("linear")
    view.set_document(_plasmid("circular"))
    assert view.mode == "linear"


def test_a_nonsense_shape_falls_back_to_the_record(qtbot):
    view = MapView()
    qtbot.addWidget(view)
    view.set_document(_plasmid("circular"))
    view.set_mode("triangular")
    assert view.mode == "circular"


def test_the_viewer_offers_the_choice_and_starts_from_the_record(qtbot, viewer, library, folder):
    record = library.new_sequence(folder, "EGFP", EGFP)
    _show(qtbot, viewer, record.item_id)

    assert [viewer.map_shape.itemData(i) for i in range(viewer.map_shape.count())] == [
        "",
        "circular",
        "linear",
    ]
    assert viewer.map_shape.currentIndex() == 0, "the record's own topology, to start"
    viewer.map_shape.setCurrentIndex(viewer.map_shape.findData("circular"))
    assert viewer.map_view.mode == "circular"
