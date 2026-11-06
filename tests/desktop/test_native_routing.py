"""A converted tool opens natively; the rest still open through the engine."""

import pytest
from PySide6.QtWidgets import QLabel

from cloneone import desktop_bridge as bridge
from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.tool_catalog import entry_for_route
from cloneone.desktop.tools.orf_finder import OrfFinderScreen
from cloneone.desktop.tools.registry import native_screen_for

KANR = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTGAAACAT"
    "GGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCGACCATC"
    "AAGCATTTTATCCGTACTCCTGATGATGCATGGTTACTCACCACTGCGATCCCCGGTAAAACAGCATTCCAGGTATTAGAAGAA"
    "TATCCTGATTCAGGTGAAAATATTGTTGATGCGCTGGCAGTGTTCCTGCGCCGGTTGCATTCGATTCCTGTTTGTAATTGTCCT"
    "TTTAACAGCGATCGCGTATTTCGTCTCGCTCAGGCGCAATCACGAATGAATAACGGTTTGGTTGATGCGAGTGATTTTGATGAC"
    "GAGCGTAATGGTTGGCCTGTTGAACAAGTCTGGAAAGAAATGCATAAGTTTTTGCCATTCTCACCGGATTCAGTCGTCACTCAT"
    "GGTGATTTCTCACTTGATAACCTTATTTTTGACGAGGGGAAATTAATAGGTTGTATTGATGTTGGACGAGTCGGAATCGCAGAC"
    "CGATACCAGGATCTTGCCATCCTATGGAACTGCCTCGGTGAGTTTTCTCCTTCATTACAGAAACGGCTTTTTCAAAAATATGGT"
    "ATTGATAATCCTGATATGAATAAATTGCAGTTTCATTTGATGCTCGATGAGTTTTTCTAA"
)
INSERTS = "P/Inserts"


class RefusingEngine:
    """An engine that fails if a native tool ever asks it to do anything."""

    ready = False
    port = None

    def __init__(self):
        self.asked = 0

    def is_running(self):
        return False

    def ensure_running(self):
        self.asked += 1
        raise AssertionError("a native tool must not start the engine")

    def wait_ready(self, timeout=60.0):
        self.asked += 1
        raise AssertionError("a native tool must not wait for the engine")

    def url_for(self, route, item_id=None):
        return f"http://127.0.0.1:1/{route}"


class StubView(QLabel):
    created = []

    def __init__(self):
        super().__init__("web view")
        self.urls = []
        StubView.created.append(self)

    def load(self, url):
        self.urls.append(url.toString())


@pytest.fixture(autouse=True)
def _reset_views():
    StubView.created = []


@pytest.fixture
def window(qtbot, library, write_genbank):
    project = library.create_project("P")
    library.create_folder(project, "Inserts")
    write_genbank(library.root / INSERTS / "KanR.gb", KANR)
    library.scan()
    record = library.index.by_path(f"{INSERTS}/KanR.gb")
    w = MainWindow(
        library,
        lock_state=LockState(False, ""),
        engine=RefusingEngine(),
        view_factory=StubView,
    )
    qtbot.addWidget(w)
    w.show()
    w.open_item(record.item_id)
    yield w, record
    w._quit_confirmed = True
    w.close()


def test_the_registry_knows_which_tools_are_native():
    from cloneone.desktop.tools.complement_reverse import ComplementReverseScreen
    from cloneone.desktop.tools.translate import TranslateScreen

    assert native_screen_for("orf-finder") is OrfFinderScreen
    assert native_screen_for("dna-translation") is TranslateScreen
    assert native_screen_for("reverse-complement") is ComplementReverseScreen
    from cloneone.desktop.tools.protein_analysis import ProteinAnalysisScreen

    assert native_screen_for("protein-analysis") is ProteinAnalysisScreen
    from cloneone.desktop.tools.design_primers import DesignPrimersScreen

    assert native_screen_for("primer-design") is DesignPrimersScreen
    # Whatever is left unconverted still opens its Streamlit page.
    assert native_screen_for(_a_web_route()) is None


def test_each_converted_tool_opens_natively_from_the_toolbar(window):
    w, record = window
    for route in ("orf-finder", "dna-translation", "reverse-complement"):
        w.open_tool(entry_for_route(route))
        screen = w.tool_pane.native_screen()
        assert screen is not None and screen.route == route
        assert screen.item_id == record.item_id
    assert StubView.created == []
    assert w.engine.asked == 0


def test_opening_orf_finder_shows_a_native_screen_and_no_web_view(window, qtbot):
    w, record = window
    w.open_tool(entry_for_route("orf-finder"))
    screen = w.tool_pane.native_screen()
    assert isinstance(screen, OrfFinderScreen)
    assert screen.item_id == record.item_id
    assert StubView.created == []
    assert w.engine.asked == 0
    assert w.tool_pane.title_label.text() == "ORF Finder"


def test_a_tool_that_is_not_converted_still_uses_the_web_view(window, qtbot):
    w, _record = window
    w.engine.ready = True
    w.engine.is_running = lambda: True
    w.open_tool(entry_for_route(_a_web_route()))
    qtbot.waitUntil(lambda: bool(StubView.created), timeout=3000)
    assert w.tool_pane.native_screen() is None


def test_changing_the_selected_item_hands_it_to_the_open_native_screen(
    window, library, write_genbank
):
    w, _record = window
    w.open_tool(entry_for_route("orf-finder"))
    write_genbank(library.root / INSERTS / "other.gb", KANR[:300])
    library.scan()
    other = library.index.by_path(f"{INSERTS}/other.gb")
    w.open_item(other.item_id)
    w.open_tool(entry_for_route("orf-finder"))
    assert w.tool_pane.native_screen().item_id == other.item_id


def test_saving_from_a_native_screen_reaches_the_library_with_its_link(window, library, qtbot):
    w, record = window
    w.open_tool(entry_for_route("orf-finder"))
    screen = w.tool_pane.native_screen()
    with qtbot.waitSignal(screen.runFinished, timeout=30000):
        screen.run_bar.button.click()
    before = {item.item_id for item in library.index.all_items()}
    screen.save_button("Save ORF candidates as CSV to library").click()
    qtbot.waitUntil(lambda: getattr(w, "active_dialog", None) is not None, timeout=5000)
    sheet = w.active_dialog
    assert sheet.name_field.text() == f"{screen.document.name}_orf_candidates"
    sheet.save_button.click()
    new = [item for item in library.index.all_items() if item.item_id not in before]
    assert [item.name for item in new] == [f"{screen.document.name}_orf_candidates"]
    saved = new[0]
    assert saved.type_label == "Table"
    assert [link.to_id for link in library.index.links_for(saved.item_id)] == [record.item_id]
    assert library.index.history_for(saved.item_id)[0].text == "Made by ORF Finder"
    assert bridge.list_pending(library.root) == []


def test_choose_another_item_opens_the_picker_and_loads_the_choice(
    window, library, write_genbank, qtbot
):
    w, _record = window
    w.open_tool(entry_for_route("orf-finder"))
    screen = w.tool_pane.native_screen()
    write_genbank(library.root / INSERTS / "second.gb", KANR[:300])
    library.scan()
    second = library.index.by_path(f"{INSERTS}/second.gb")
    screen.change_item_button.click()
    dialog = w.tool_pane._item_dialog
    qtbot.addWidget(dialog)
    row = next(
        index
        for index in range(dialog.list.count())
        if dialog.list.item(index).text().startswith("second")
    )
    dialog.list.setCurrentRow(row)
    dialog.accept()
    assert screen.item_id == second.item_id
    assert "second" in w.tool_pane.item_label.text()


def test_every_native_tool_opens_with_only_its_main_results(window, qtbot, library):
    """One format across the tools: the main result is shown, the rest are ticks."""
    from cloneone.desktop.tools.registry import native_routes

    w, record = window
    prepare = {
        "reverse-complement": lambda s: list(s.operation_checks.values())[2].setChecked(True),
    }
    for route in native_routes():
        if route == "protein-analysis":
            continue  # needs a protein item; covered in its own tests
        w.open_item(record.item_id)
        w.open_tool(entry_for_route(route))
        screen = w.tool_pane.native_screen()
        if route in prepare:
            prepare[route](screen)
        if screen.run_bar.button.isEnabled():
            with qtbot.waitSignal(screen.runFinished, timeout=60000):
                screen.run_bar.button.click()
        # A reading screen, such as a guide, has no Run: it is already showing.
        ticks = {title: tick.isChecked() for title, tick in screen._sections.items()}
        if not ticks:
            continue
        assert any(ticks.values()), f"{route}: nothing is shown"
        assert not all(ticks.values()) or len(ticks) == 1, f"{route}: everything is shown at once"
        assert screen.sections_bar.isVisibleTo(screen), route


def _a_web_route() -> str:
    """A tool that still opens its Streamlit page, whichever is left unconverted."""
    from cloneone.desktop.tool_catalog import TOOL_GROUPS
    from cloneone.desktop.tools.registry import native_screen_for

    return next(
        entry.route
        for group in TOOL_GROUPS
        for entry in group.entries
        if native_screen_for(entry.route) is None
    )
