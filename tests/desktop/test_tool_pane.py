"""The tool pane, Unsaved results, the Save sheet and quitting with unsaved results."""

from pathlib import Path

import pytest
from PySide6.QtWidgets import QMessageBox

from cloneone import desktop_bridge as bridge
from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.tool_catalog import entry_for_route
from cloneone.desktop.tool_pane import ToolPane

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"
INSERTS = "Sequence Library/GFP expression in E. coli/Inserts"
PRIMERS = "Sequence Library/GFP expression in E. coli/Primers"


@pytest.fixture
def pane(qtbot, library):
    widget = ToolPane(library_root=library.root, store=library)
    qtbot.addWidget(widget)
    return widget


@pytest.fixture
def window(qtbot, library):
    project = library.create_project("GFP expression in E. coli")
    library.create_folder(project, "Inserts")
    library.create_folder(project, "Primers")
    insert = library.new_sequence(INSERTS, "EGFP CDS", EGFP)
    w = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(w)
    w.show()
    w.open_item(insert.item_id)
    yield w, insert
    # Let teardown close the window even if a test left an unsaved result, and stop its
    # timers before the library fixture closes the index.
    w._quit_confirmed = True
    w.close()


def test_tool_pane_opens_a_native_screen(pane):
    """Every tool is a Mac screen; the pane starts nothing and loads no page."""

    pane.open_tool(entry_for_route("primer-design"), None)
    assert pane.native_screen() is not None
    assert pane.title_label.text() == "Design Primers"
    assert not hasattr(pane, "engine")


def test_returning_to_a_tool_keeps_its_screen(pane):
    primers = entry_for_route("primer-design")
    pane.open_tool(primers, None)
    first = pane.native_screen()
    pane.open_tool(entry_for_route("orf-finder"), None)
    pane.open_tool(primers, None)
    assert pane.native_screen() is first


def test_a_pane_without_a_library_says_so(qtbot, library):
    widget = ToolPane(library_root=library.root, store=None)
    qtbot.addWidget(widget)
    widget.show()
    widget.open_tool(entry_for_route("primer-design"), None)
    assert widget.native_screen() is None
    assert "not available in this window" in widget.error_label.text()


def test_a_tool_opens_in_its_own_tab_in_the_middle(qtbot, window):
    """Analysis belongs in the middle of the window, each tool in its own tab."""

    w, insert = window
    w.sidebar.select_key(f"item:{insert.item_id}")
    w.toolbar_actions["primers"].trigger()  # a native screen
    pane = w.tool_pane
    assert w.centre_tabs.currentWidget() is pane
    assert w.centre_tabs.tabText(w.centre_tabs.indexOf(pane)) == "Design Primers"
    assert pane.title_label.text() == "Design Primers"
    assert pane.native_screen() is not None
    pane.close_button.click()
    assert w.centre_tabs.indexOf(pane) < 0
    assert "Design Primers" not in [w.centre_tabs.tabText(i) for i in range(w.centre_tabs.count())]

    # Every tool is native now, so no tool opens a web view.
    w.open_tool(entry_for_route("sequenced-construct-validation"))
    pane = w.tool_pane
    assert w.centre_tabs.currentWidget() is pane
    screen = pane.native_screen()
    assert screen is not None and screen.item_id is None
    screen.set_item(insert.item_id)
    assert insert.name in screen.item_label.text()
    pane.close_button.click()
    assert w.centre_tabs.indexOf(pane) < 0


def test_the_middle_keeps_its_width_when_a_tool_opens(window):
    """The tool takes the middle, which already has the width to hold it."""

    w, _insert = window
    w.resize(1400, 880)
    w.show()
    before = w.splitter.sizes()
    w.toolbar_actions["primers"].trigger()
    assert w.splitter.sizes() == before
    # The repository, the strip that is only there when it is hidden, the work.
    assert w.splitter.sizes()[-1] > w.splitter.sizes()[0]
    w.tool_pane.close_button.click()
    assert w.splitter.sizes() == before


def test_full_width_hides_everything_but_the_tool(window):
    """Full width gives the analysis the window: the repository goes."""

    w, _insert = window
    w.show()
    w.toolbar_actions["primers"].trigger()
    w.tool_pane.full_width_button.click()
    assert not w.sidebar.isVisible()
    assert w.centre_tabs.currentWidget() is w.tool_pane
    w.tool_pane.full_width_button.click()
    assert w.sidebar.isVisible()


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
    assert sheet.destination_label.text().endswith(
        str(Path("Primers") / "EGFP cloning primers.fasta")
    )
    sheet.save_button.click()
    (record,) = library.items_in(PRIMERS)
    assert record.name == "EGFP cloning primers"
    assert library.index.links_for(record.item_id)[0].to_id == insert.item_id
    assert w._selected_item_id == record.item_id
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


def test_the_panes_always_fit_the_window(window):
    """Opening a tool in a narrow window never pushes a pane off the screen."""

    from cloneone.desktop.main_window import MIN_CENTRE_WIDTH

    w, _insert = window
    w.resize(900, 700)
    w.show()
    room = w.splitter.width()
    w.open_tool(entry_for_route("cds-expression-cloning"), "Restriction cloning")
    sizes = w.splitter.sizes()
    assert sum(sizes) <= room
    assert sizes[0] > 0 and sizes[-1] > 0  # no pane is squeezed out of existence
    assert sizes[-1] >= MIN_CENTRE_WIDTH
    # Switching back and forth keeps them inside the window.
    w.close_tool()
    w.open_tool(entry_for_route("orf-finder"))
    assert sum(w.splitter.sizes()) <= w.splitter.width()


def test_the_repository_keeps_its_width(window):
    """It is a list of names, not a pane to be dragged about."""

    w, _insert = window
    w.resize(1400, 880)
    w.show()
    w.align_library_to_toolbar()
    kept = w.sidebar.width()
    assert w.sidebar.minimumWidth() == w.sidebar.maximumWidth() == kept
    assert not w.splitter.handle(1).isEnabled()
    # Widening the window gives the room to the work, not to the repository.
    w.resize(1700, 880)
    w.show()
    assert w.sidebar.width() == kept
