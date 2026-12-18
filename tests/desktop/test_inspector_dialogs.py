from pathlib import Path

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QFileDialog, QMessageBox

from cloneone.desktop.item_list import item_ids_from_mime
from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.tools.item_picker import FOLDER_ROLE, FolderPickerDialog

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"
INSERTS = "Sequence Library/GFP expression in E. coli/Inserts"


@pytest.fixture
def window(qtbot, library):
    project = library.create_project("GFP expression in E. coli")
    library.create_folder(project, "Inserts")
    library.create_folder(project, "Vectors")
    w = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(w)
    w.sidebar.select_key(INSERTS)
    return w


def test_new_sequence_dialog_creates_item_in_selected_folder(window, library):
    window.toolbar_actions["new_sequence"].trigger()
    dialog = window.active_dialog
    assert dialog.folder_combo.currentData() == INSERTS
    dialog.name_field.setText("EGFP start")
    dialog.text_field.setPlainText(EGFP)
    dialog.topology_combo.setCurrentText("Circular")
    dialog.accept()
    assert dialog.result() == QDialog.DialogCode.Accepted
    (record,) = library.items_in(INSERTS)
    assert (record.name, record.topology) == ("EGFP start", "circular")
    assert f"item:{record.item_id}" in list(window.sidebar.keys())


def test_no_sheet_takes_the_macos_sheet_flag(window, library):
    """A Qt sheet window never becomes the key window on macOS, so the keyboard
    cannot reach it: measured by posting real key events, which arrive in a plain
    dialog and never in a sheet. The dialogs stay window-modal without that flag."""
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    opens = [window.new_project, window.new_folder, window.new_sequence]
    opens.append(lambda: window.rename_item(record.item_id))
    for open_sheet in opens:
        open_sheet()
        sheet = window.active_dialog
        # Qt.Sheet on a dialog makes the type Drawer (Dialog | Sheet); a plain
        # Dialog is the one that reaches the keyboard.
        kind = sheet.windowFlags() & Qt.WindowType.WindowType_Mask
        assert kind == Qt.WindowType.Dialog, kind
        assert sheet.windowModality() == Qt.WindowModality.WindowModal
        sheet.reject()


def test_each_sheet_opens_with_the_cursor_in_its_first_field(window, library):
    from PySide6.QtTest import QTest

    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    for open_sheet in (window.new_project, window.new_folder, window.new_sequence):
        open_sheet()
        sheet = window.active_dialog
        assert sheet.focusWidget() is sheet.name_field, open_sheet.__name__
        QTest.keyClicks(sheet.focusWidget(), "Typed name")
        assert sheet.name_field.text() == "Typed name", open_sheet.__name__
        sheet.reject()
    window.rename_item(record.item_id)
    sheet = window.active_dialog
    assert sheet.focusWidget() is sheet.name_field
    # The old name is selected, so typing replaces it instead of adding to it.
    assert sheet.name_field.selectedText() == "EGFP"
    QTest.keyClicks(sheet.focusWidget(), "EGFP CDS")
    assert sheet.name_field.text() == "EGFP CDS"
    sheet.reject()


def test_illegal_name_shows_message_and_keeps_dialog_open(window, library):
    window.toolbar_actions["new_sequence"].trigger()
    dialog = window.active_dialog
    dialog.name_field.setText("bad/name")
    dialog.text_field.setPlainText(EGFP)
    dialog.accept()
    assert dialog.result() != QDialog.DialogCode.Accepted
    assert dialog.error_label.isVisibleTo(dialog)
    assert "/" in dialog.error_label.text()
    assert library.items_in(INSERTS) == []


def test_new_project_and_folder_sheets(window, library):
    window.toolbar_actions["new_project"].trigger()
    project_dialog = window.active_dialog
    project_dialog.name_field.setText("Shared parts")
    project_dialog.accept()
    assert "Sequence Library/Shared parts" in list(window.sidebar.keys())
    window.sidebar.select_key(INSERTS)
    window.toolbar_actions["new_folder"].trigger()
    folder_dialog = window.active_dialog
    assert folder_dialog.folder_combo.currentData() == INSERTS
    folder_dialog.name_field.setText("Old")
    folder_dialog.accept()
    assert f"{INSERTS}/Old" in list(window.sidebar.keys())


def test_rename_sheet_renames_item(window, library):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    window.sidebar.itemAction.emit("rename", record.item_id)
    dialog = window.active_dialog
    assert dialog.name_field.text() == "EGFP"
    dialog.name_field.setText("EGFP CDS")
    dialog.accept()
    assert library.index.get(record.item_id).name == "EGFP CDS"


def test_import_copies_into_the_folder_that_was_chosen(window, library, tmp_path, monkeypatch):
    """The sheet names the folder; the file is copied there, original intact."""

    source = tmp_path / "EGFP.fasta"
    source.write_text(">EGFP\n" + EGFP + "\n", encoding="utf-8")
    monkeypatch.setattr(
        QFileDialog, "getOpenFileNames", staticmethod(lambda *a, **k: ([str(source)], ""))
    )
    window.toolbar_actions["import"].trigger()
    sheet = window.active_dialog
    assert sheet.select_folder(INSERTS)
    sheet._accept_if_ready()
    assert [r.name for r in library.items_in(INSERTS)] == ["EGFP"]
    assert source.exists()


def test_drop_files_on_folder_imports_copies(window, library, tmp_path):
    source = tmp_path / "pUC19.fasta"
    source.write_text(">pUC19\n" + EGFP * 3 + "\n", encoding="utf-8")
    window.sidebar.filesDropped.emit([str(source)], INSERTS)
    assert [r.name for r in library.items_in(INSERTS)] == ["pUC19"]
    window.sidebar.filesDropped.emit(
        [str(source)], "Sequence Library/GFP expression in E. coli/Vectors"
    )
    assert [
        r.name for r in library.items_in("Sequence Library/GFP expression in E. coli/Vectors")
    ] == ["pUC19"]
    assert source.exists()


VECTORS = "Sequence Library/GFP expression in E. coli/Vectors"


def _drop_on_folder(window, key, mime):
    from PySide6.QtCore import QPointF
    from PySide6.QtGui import QDropEvent

    tree = window.sidebar.tree
    point = QPointF(tree.visualItemRect(window.sidebar._items[key]).center())
    event = QDropEvent(
        point,
        Qt.DropAction.MoveAction,
        mime,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    tree.dropEvent(event)
    return event


def test_dragging_items_onto_a_folder_moves_them(window, library, qtbot):
    first = library.new_sequence(INSERTS, "EGFP", EGFP)
    second = library.new_sequence(INSERTS, "EGFP short", EGFP[:60])
    window.refresh_library()
    window.show()
    qtbot.waitExposed(window)
    tree = window.sidebar.tree
    assert tree.dragEnabled()
    entries = [window.sidebar._items[f"item:{r.item_id}"] for r in (first, second)]
    mime = tree.mimeData(entries)
    with qtbot.waitSignal(window.sidebar.itemsDropped) as blocker:
        _drop_on_folder(window, VECTORS, mime)
    assert sorted(blocker.args[0]) == sorted([first.item_id, second.item_id])
    assert blocker.args[1] == VECTORS
    assert library.items_in(INSERTS) == []
    assert sorted(r.name for r in library.items_in(VECTORS)) == ["EGFP", "EGFP short"]
    assert library.index.history_for(first.item_id)[-1].text == (
        "Moved from GFP expression in E. coli › Inserts"
    )


def test_items_cannot_be_dragged_out_of_trash_or_a_read_only_library(window, library, qtbot):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    library.trash_items([record.item_id])
    window.refresh_library()
    tree = window.sidebar.tree
    trashed_entry = window.sidebar._items[f"item:{record.item_id}"]
    assert not item_ids_from_mime(tree.mimeData([trashed_entry]))
    reader = MainWindow(library, lock_state=LockState(True, "someone on another Mac"))
    qtbot.addWidget(reader)
    assert not reader.sidebar.tree.dragEnabled()


def test_notes_and_tags_persist_after_reopen(window, library, qtbot):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    window.open_item_tab(record.item_id)
    details = window.item_details(record.item_id)
    details.tags_field.setText("insert, EGFP")
    details.tags_field.editingFinished.emit()
    details.notes_field.setPlainText("Glycerol stock box 4")
    details.save_notes()
    # Closing the tab and opening it again reads them back from the library.
    window.centre_tabs.tabCloseRequested.emit(window.centre_tabs.currentIndex())
    window.open_item_tab(record.item_id)
    reopened = window.item_details(record.item_id)
    assert reopened.tags_field.text() == "insert, EGFP"
    assert reopened.notes_field.toPlainText() == "Glycerol stock box 4"
    assert library.index.get(record.item_id).tags == ("insert", "EGFP")


def test_inspector_shows_saved_path_and_links(window, library):
    vector = library.new_sequence(INSERTS, "vector", EGFP, topology="circular")
    construct = library.new_sequence(INSERTS, "construct", EGFP + "AAA")
    library.index.add_link(construct.item_id, vector.item_id, "made from")
    window.refresh_library()
    window.open_item_tab(construct.item_id)
    details = window.item_details(construct.item_id)
    assert details.path_label.text().endswith(str(Path("Inserts") / "construct.gb"))
    buttons = details.link_buttons()
    assert [b.text() for b in buttons] == ["vector"]
    buttons[0].click()
    assert window._selected_item_id == vector.item_id
    assert vector.item_id in window._item_tabs


def test_show_in_finder_reveals_file(window, library, monkeypatch):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    window.open_item_tab(record.item_id)
    calls = []
    monkeypatch.setattr("cloneone.desktop.host.reveal", lambda path, **k: calls.append(path))
    window.item_details(record.item_id).finder_button.click()
    assert calls == [library.path_of(record.item_id)]


def test_finder_rename_updates_list(window, library):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    path = library.path_of(record.item_id)
    path.rename(path.with_name("EGFP from Finder.gb"))
    window.watcher.rescan()
    entry = window.sidebar._items[f"item:{record.item_id}"]
    assert entry.text(0) == "EGFP from Finder"


def test_empty_trash_asks_first(window, library):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    library.trash_items([record.item_id])
    window.refresh_library()
    window.sidebar.folderAction.emit("empty_trash", "smart:trash")
    box = window.active_dialog
    assert isinstance(box, QMessageBox)
    box.reject()
    assert library.trashed() != []
    window.sidebar.folderAction.emit("empty_trash", "smart:trash")
    window.active_dialog.button_for_empty.click()
    assert library.trashed() == []


def test_an_empty_folder_holds_nothing_and_a_filled_one_shows_what_it_holds(window, library):
    window.show()
    folder = window.sidebar._items[INSERTS]
    assert folder.childCount() == 0
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    folder = window.sidebar._items[INSERTS]
    assert [folder.child(i).text(0) for i in range(folder.childCount())] == ["EGFP"]
    assert f"item:{record.item_id}" in list(window.sidebar.keys())


def _import_sheet(window, monkeypatch, chosen):
    """Open Import and hand back the folder sheet it always shows."""

    monkeypatch.setattr(
        MainWindow, "_choose_files_to_import", lambda self, folder: chosen.append(folder)
    )
    window.toolbar_actions["import"].trigger()
    sheet = window.active_dialog
    assert isinstance(sheet, FolderPickerDialog)
    return sheet


def _tree_folders(sheet):
    found = []

    def walk(entry):
        found.append(
            (entry.data(0, FOLDER_ROLE), bool(entry.flags() & Qt.ItemFlag.ItemIsSelectable))
        )
        for index in range(entry.childCount()):
            walk(entry.child(index))

    for index in range(sheet.folders.topLevelItemCount()):
        walk(sheet.folders.topLevelItem(index))
    return found


def test_import_always_asks_which_folder(window, monkeypatch):
    """Where the files land is chosen every time, not taken from the sidebar."""

    chosen = []
    window.sidebar.select_key("smart:trash")
    sheet = _import_sheet(window, monkeypatch, chosen)
    assert sheet.select_folder(INSERTS)
    sheet._accept_if_ready()
    assert chosen == [INSERTS]


def test_import_asks_even_when_a_folder_is_selected(window, monkeypatch):
    """The sidebar's folder is the suggestion, not the silent answer."""

    chosen = []
    window.sidebar.select_key(INSERTS)
    sheet = _import_sheet(window, monkeypatch, chosen)
    # It opens on that folder, so the common case is still one keystroke.
    assert sheet.current_folder() == INSERTS
    assert chosen == []  # nothing has been imported yet
    sheet.reject()
    assert chosen == []


def test_import_never_offers_the_library_itself_as_a_destination(window, monkeypatch):
    """A file imported to the top of a library sits outside every project."""

    chosen = []
    window.sidebar.select_key("smart:trash")
    sheet = _import_sheet(window, monkeypatch, chosen)
    folders = _tree_folders(sheet)
    assert folders
    # The library is in the tree, so it reads as the repository does, but it
    # cannot be chosen; the annotation side is not there at all.
    assert ("Sequence Library", False) in folders
    assert all(path.startswith("Sequence Library") for path, _selectable in folders)
    assert not any(path.startswith("Annotation Library") for path, _selectable in folders)
    assert (INSERTS, True) in folders
    sheet.reject()


def test_import_cannot_be_confirmed_until_a_folder_is_chosen(window, monkeypatch):
    """A library selected in the tree is not an answer, and OK stays off."""

    chosen = []
    window.sidebar.select_key("smart:trash")
    sheet = _import_sheet(window, monkeypatch, chosen)
    sheet.folders.setCurrentItem(None)
    assert sheet.current_folder() is None
    assert not sheet.ok_button.isEnabled()
    sheet._accept_if_ready()
    assert chosen == []  # the file chooser never opened
    assert sheet.select_folder(INSERTS)
    assert sheet.ok_button.isEnabled()
    assert "Inserts" in sheet.destination.text()
    sheet.reject()
