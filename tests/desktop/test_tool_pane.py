"""The tool pane, Unsaved results, the Save sheet and quitting with unsaved results."""

from types import SimpleNamespace

import pytest
from PySide6.QtWidgets import QLabel, QMessageBox

from cloneone import desktop_bridge as bridge
from cloneone.desktop.engine import EngineError
from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.tool_catalog import entry_for_route
from cloneone.desktop.tool_pane import ToolPane

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"
INSERTS = "GFP expression in E. coli/Inserts"
PRIMERS = "GFP expression in E. coli/Primers"


class StubEngine:
    def __init__(self, error=None):
        self.error = error
        self.ready = error is None
        self.port = 8601
        self.config = SimpleNamespace(token="t", log_path="/logs/engine.log")
        self.restarts = 0

    def is_running(self):
        return self.error is None

    def ensure_running(self):
        if self.error:
            raise self.error

    def wait_ready(self, timeout=60.0):
        if self.error:
            raise self.error

    def restart(self, timeout=60.0):
        self.restarts += 1
        self.error = None
        self.ready = True

    def url_for(self, route, item_id=None):
        return f"http://127.0.0.1:8601/{route}?token=t" + (f"&item={item_id}" if item_id else "")


class StubView(QLabel):
    created = []

    def __init__(self):
        super().__init__("tool")
        self.urls = []
        StubView.created.append(self)

    def load(self, url):
        self.urls.append(url.toString())


@pytest.fixture(autouse=True)
def _reset_views():
    StubView.created = []


@pytest.fixture
def pane(qtbot, library):
    widget = ToolPane(StubEngine(), library_root=library.root, view_factory=StubView)
    qtbot.addWidget(widget)
    return widget


@pytest.fixture
def window(qtbot, library):
    project = library.create_project("GFP expression in E. coli")
    library.create_folder(project, "Inserts")
    library.create_folder(project, "Primers")
    insert = library.new_sequence(INSERTS, "EGFP CDS", EGFP)
    w = MainWindow(
        library, lock_state=LockState(False, ""), engine=StubEngine(), view_factory=StubView
    )
    qtbot.addWidget(w)
    w.show()
    w.open_item(insert.item_id)
    yield w, insert
    # Let teardown close the window even if a test left an unsaved result, and stop its
    # timers before the library fixture closes the index.
    w._quit_confirmed = True
    w.close()


def test_tool_pane_loads_tool_with_item(qtbot, pane):
    pane.open_tool(entry_for_route("primer-design"), "item42")
    qtbot.waitUntil(lambda: bool(StubView.created and StubView.created[0].urls), timeout=3000)
    assert StubView.created[0].urls == ["http://127.0.0.1:8601/primer-design?token=t&item=item42"]
    assert pane.title_label.text() == "Design Primers"


def test_returning_to_a_tool_keeps_its_view(qtbot, pane):
    primers = entry_for_route("primer-design")
    pane.open_tool(primers, "a")
    pane.open_tool(entry_for_route("orf-finder"), "a")
    pane.open_tool(primers, "a")
    qtbot.waitUntil(lambda: pane.current_view() is StubView.created[0], timeout=3000)
    assert len(StubView.created[0].urls) == 1


def test_only_the_last_two_tool_views_stay_alive(qtbot, pane):
    for route in ("primer-design", "orf-finder", "restriction-sites"):
        pane.open_tool(entry_for_route(route), None)
    qtbot.waitUntil(lambda: len(StubView.created) == 3, timeout=3000)
    assert pane.live_routes() == ["orf-finder", "restriction-sites"]


def test_tool_pane_shows_error_state_with_log_path(qtbot, library):
    engine = StubEngine(
        EngineError("CloneOne's tool engine stopped again. Details are in /logs/engine.log.")
    )
    widget = ToolPane(engine, library_root=library.root, view_factory=StubView)
    qtbot.addWidget(widget)
    widget.show()
    widget.open_tool(entry_for_route("primer-design"), None)
    qtbot.waitUntil(lambda: widget.error_label.isVisible(), timeout=3000)
    assert "/logs/engine.log" in widget.error_label.text()
    assert widget.retry_button.isVisible()
    widget.retry_button.click()
    qtbot.waitUntil(lambda: bool(StubView.created and StubView.created[0].urls), timeout=3000)
    assert engine.restarts == 1


def test_an_engine_that_stops_after_a_tool_loaded_is_reported(qtbot, pane):
    pane.show()
    pane.open_tool(entry_for_route("primer-design"), None)
    qtbot.waitUntil(lambda: pane.current_view() is not None, timeout=3000)
    pane.engine.error = EngineError("stopped")  # the engine process has gone
    qtbot.waitUntil(lambda: pane.error_label.isVisible(), timeout=5000)
    assert "stopped" in pane.error_label.text()
    assert "/logs/engine.log" in pane.error_label.text()
    assert pane.retry_button.isVisible()
    assert pane.live_routes() == []
    pane.retry_button.click()
    qtbot.waitUntil(lambda: pane.current_view() is not None, timeout=3000)
    assert pane.engine.restarts == 1
    assert len(StubView.created) == 2


def test_download_safety_net_writes_pending(pane, library, tmp_path):
    pane.open_tool(entry_for_route("primer-design"), "item42")
    downloaded = tmp_path / "map.png"
    downloaded.write_bytes(b"\x89PNG")
    pane.store_download(downloaded, "image/png")
    (result,) = bridge.list_pending(library.root)
    assert (result.file_name, result.tool_title, result.input_ids) == (
        "map.png",
        "Design Primers",
        ("item42",),
    )


def test_opening_tool_replaces_inspector_and_close_restores_it(qtbot, window):
    """Whichever kind of tool opens, it takes the inspector's place and gives it back."""
    w, insert = window
    w.toolbar_actions["primers"].trigger()  # a native screen
    assert w.side_panel.currentWidget() is w.tool_pane
    assert w.tool_pane.item_label.text() == "EGFP CDS"
    assert w.tool_pane.native_screen() is not None
    w.tool_pane.close_button.click()
    assert w.side_panel.currentWidget() is w.inspector

    w.open_tool(entry_for_route(_a_web_route()))  # a Streamlit page
    assert w.side_panel.currentWidget() is w.tool_pane
    qtbot.waitUntil(lambda: bool(StubView.created and StubView.created[0].urls), timeout=5000)
    assert StubView.created[0].urls[0].endswith(f"item={insert.item_id}")
    w.tool_pane.close_button.click()
    assert w.side_panel.currentWidget() is w.inspector


def test_tool_pane_opens_at_480_px_and_closing_restores_layout(window):
    w, _insert = window
    w.resize(1400, 880)
    before = w.splitter.sizes()
    assert before[2] < 480
    w.toolbar_actions["primers"].trigger()
    assert w.splitter.sizes()[2] >= 480
    w.tool_pane.close_button.click()
    assert w.splitter.sizes() == before


def test_full_width_hides_library_and_viewer(window):
    w, _insert = window
    w.toolbar_actions["primers"].trigger()
    w.tool_pane.full_width_button.click()
    assert not w.sidebar.isVisible() and not w.center_splitter.isVisible()
    w.tool_pane.full_width_button.click()
    assert w.sidebar.isVisible() and w.center_splitter.isVisible()


def _pending(library, insert, data=b">F\nCCGCATATG\n", name="primers.fasta"):
    return bridge.write_pending_result(
        data=data,
        file_name=name,
        mime="text/plain",
        tool_route="primer-design",
        tool_title="Design Primers",
        input_ids=[insert.item_id],
        environ={bridge.ENV_ROOT: str(library.root)},
    )


def test_unsaved_results_section_appears_and_disappears(window, library):
    w, insert = window
    result = _pending(library, insert)
    w.pending_watcher.check_now()
    key = f"pending:{result.result_id}"
    assert key in w.sidebar.keys()
    sheet = w.active_dialog
    sheet.discard_pending_now()
    w.pending_watcher.check_now()
    assert key not in w.sidebar.keys()


def test_save_sheet_saves_with_links(window, library):
    w, insert = window
    _pending(library, insert)
    w.pending_watcher.check_now()
    sheet = w.active_dialog
    assert sheet.folder_combo.currentData() == INSERTS
    assert sheet.name_field.text() == "primers"
    sheet.folder_combo.setCurrentIndex(sheet.folder_combo.findData(PRIMERS))
    sheet.name_field.setText("EGFP cloning primers")
    assert sheet.destination_label.text().endswith("Primers/EGFP cloning primers.fasta")
    sheet.save_button.click()
    (record,) = library.items_in(PRIMERS)
    assert record.name == "EGFP cloning primers"
    assert library.index.links_for(record.item_id)[0].to_id == insert.item_id
    assert w.viewer.current_item_id == record.item_id
    assert bridge.list_pending(library.root) == []


def test_save_sheet_clash_offers_keep_both_and_replace(window, library):
    w, insert = window
    _pending(
        library, insert, name="EGFP CDS.gb", data=(library.path_of(insert.item_id).read_bytes())
    )
    w.pending_watcher.check_now()
    sheet = w.active_dialog
    sheet.save_button.click()
    assert sheet.isVisible()
    assert "already exists" in sheet.error_label.text()
    assert sheet.keep_both_button.isVisible() and sheet.replace_button.isVisible()
    sheet.keep_both_button.click()
    assert [r.name for r in library.items_in(INSERTS)] == ["EGFP CDS", "EGFP CDS 2"]


def test_genbank_result_offers_fasta(window, library):
    w, insert = window
    _pending(
        library, insert, name="construct.gb", data=library.path_of(insert.item_id).read_bytes()
    )
    w.pending_watcher.check_now()
    sheet = w.active_dialog
    assert sheet.format_combo.isVisible()
    assert [sheet.format_combo.itemText(i) for i in range(sheet.format_combo.count())] == [
        "GenBank (.gb)",
        "FASTA (.fasta)",
    ]


def test_quit_with_pending_results_asks(window, library):
    w, insert = window
    _pending(library, insert)
    w.pending_watcher.check_now()
    w.active_dialog.reject()
    w.close()
    assert w.isVisible()
    box = w.active_dialog
    assert isinstance(box, QMessageBox)
    assert "1 tool result" in box.text()
    box.quit_button.click()
    assert not w.isVisible()


def test_save_sheet_without_any_project_says_what_to_do(qtbot, library):
    from cloneone.desktop.save_sheet import SaveResultSheet

    result = bridge.write_pending_result(
        data=b">F\nCCGCATATG\n",
        file_name="primers.fasta",
        mime="text/plain",
        tool_route="primer-design",
        tool_title="Design Primers",
        input_ids=[],
        environ={bridge.ENV_ROOT: str(library.root)},
    )
    sheet = SaveResultSheet(library, result, [], None)
    qtbot.addWidget(sheet)
    sheet.show()
    assert not sheet.save_button.isEnabled()
    assert sheet.error_label.isVisible()
    assert "Create a project first" in sheet.error_label.text()
    assert sheet.later_button.isEnabled() and sheet.discard_button.isEnabled()


def test_save_sheet_cleans_a_name_a_file_cannot_have(qtbot, library):
    """A record named from a FASTA header carries | and :, which no file name may hold."""
    from cloneone.desktop.save_sheet import SaveResultSheet

    project = library.create_project("P")
    result = bridge.write_pending_result(
        data=b"rank,candidate\n1,orf_1\n",
        file_name="ref|NC_000913.3|:c2003606-2002110_orf_candidates.csv",
        mime="text/csv",
        tool_route="orf-finder",
        tool_title="ORF Finder",
        input_ids=[],
        environ={bridge.ENV_ROOT: str(library.root)},
    )
    sheet = SaveResultSheet(library, result, [(project, project)], project)
    qtbot.addWidget(sheet)
    assert sheet.name_field.text() == "ref-NC_000913.3-c2003606-2002110_orf_candidates"
    sheet.save_button.click()
    assert sheet.error_label.text() == ""
    (saved,) = [item for item in library.index.all_items() if item.kind == "attachment"]
    assert saved.name == "ref-NC_000913.3-c2003606-2002110_orf_candidates"
    assert saved.rel_path.endswith(".csv")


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
