import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QFileDialog, QMessageBox

from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"
INSERTS = "GFP expression in E. coli/Inserts"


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
    assert window.item_list.model.rowCount() == 1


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
    window.sidebar.new_project_button.click()
    project_dialog = window.active_dialog
    project_dialog.name_field.setText("Shared parts")
    project_dialog.accept()
    assert "Shared parts" in window.sidebar.keys()
    window.sidebar.select_key(INSERTS)
    window.toolbar_actions["new_folder"].trigger()
    folder_dialog = window.active_dialog
    assert folder_dialog.folder_combo.currentData() == INSERTS
    folder_dialog.name_field.setText("Old")
    folder_dialog.accept()
    assert f"{INSERTS}/Old" in window.sidebar.keys()


def test_rename_sheet_renames_item(window, library):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    window.item_list.renameRequested.emit(record.item_id)
    dialog = window.active_dialog
    assert dialog.name_field.text() == "EGFP"
    dialog.name_field.setText("EGFP CDS")
    dialog.accept()
    assert library.index.get(record.item_id).name == "EGFP CDS"


def test_import_copies_into_current_folder(window, library, tmp_path, monkeypatch):
    source = tmp_path / "EGFP.fasta"
    source.write_text(">EGFP\n" + EGFP + "\n")
    monkeypatch.setattr(
        QFileDialog, "getOpenFileNames", staticmethod(lambda *a, **k: ([str(source)], ""))
    )
    window.toolbar_actions["import"].trigger()
    assert [r.name for r in library.items_in(INSERTS)] == ["EGFP"]
    assert source.exists()


def test_drop_files_on_folder_imports_copies(window, library, tmp_path):
    source = tmp_path / "pUC19.fasta"
    source.write_text(">pUC19\n" + EGFP * 3 + "\n")
    window.item_list.filesDropped.emit([str(source)])
    assert [r.name for r in library.items_in(INSERTS)] == ["pUC19"]
    window.sidebar.filesDropped.emit([str(source)], "GFP expression in E. coli/Vectors")
    assert [r.name for r in library.items_in("GFP expression in E. coli/Vectors")] == ["pUC19"]
    assert source.exists()


VECTORS = "GFP expression in E. coli/Vectors"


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
    window.item_list.table.selectAll()
    assert window.item_list.table.dragEnabled()
    mime = window.item_list.drag_mime()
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
    window.sidebar.select_key("smart:trash")
    assert not window.item_list.table.dragEnabled()
    reader = MainWindow(library, lock_state=LockState(True, "someone on another Mac"))
    qtbot.addWidget(reader)
    reader.sidebar.select_key(INSERTS)
    assert not reader.item_list.table.dragEnabled()


def test_notes_and_tags_persist_after_reopen(window, library, qtbot):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    window.show_item(record.item_id)
    window.inspector.tags_field.setText("insert, EGFP")
    window.inspector.tags_field.editingFinished.emit()
    window.inspector.notes_field.setPlainText("Glycerol stock box 4")
    window.inspector.save_notes()
    other = library.new_sequence(INSERTS, "other", EGFP)
    window.show_item(other.item_id)
    window.show_item(record.item_id)
    assert window.inspector.tags_field.text() == "insert, EGFP"
    assert window.inspector.notes_field.toPlainText() == "Glycerol stock box 4"
    assert library.index.get(record.item_id).tags == ("insert", "EGFP")


def test_inspector_shows_saved_path_and_links(window, library):
    vector = library.new_sequence(INSERTS, "vector", EGFP, topology="circular")
    construct = library.new_sequence(INSERTS, "construct", EGFP + "AAA")
    library.index.add_link(construct.item_id, vector.item_id, "made from")
    window.refresh_library()
    window.show_item(construct.item_id)
    assert window.inspector.path_label.text().endswith("Inserts/construct.gb")
    buttons = window.inspector.link_buttons()
    assert [b.text() for b in buttons] == ["vector"]
    buttons[0].click()
    assert window.viewer.current_item_id == vector.item_id


def test_show_in_finder_reveals_file(window, library, monkeypatch):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.show_item(record.item_id)
    calls = []
    monkeypatch.setattr(
        "cloneone.desktop.inspector.subprocess.run", lambda args, **k: calls.append(args)
    )
    window.inspector.finder_button.click()
    assert calls == [["open", "-R", str(library.path_of(record.item_id))]]


def test_finder_rename_updates_list(window, library):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    path = library.path_of(record.item_id)
    path.rename(path.with_name("EGFP from Finder.gb"))
    window.watcher.rescan()
    names = [
        window.item_list.model.record_at(r).name for r in range(window.item_list.model.rowCount())
    ]
    assert names == ["EGFP from Finder"]
    assert window.item_list.model.record_at(0).item_id == record.item_id


def test_empty_trash_asks_first(window, library):
    record = library.new_sequence(INSERTS, "EGFP", EGFP)
    library.trash_items([record.item_id])
    window.refresh_library()
    window.sidebar.select_key("smart:trash")
    window.item_list.emptyTrashRequested.emit()
    box = window.active_dialog
    assert isinstance(box, QMessageBox)
    box.reject()
    assert library.trashed() != []
    window.item_list.emptyTrashRequested.emit()
    window.active_dialog.button_for_empty.click()
    assert library.trashed() == []


def test_empty_folder_shows_drop_area(window, library):
    window.show()
    assert window.item_list.empty_label.isVisible()
    assert "Drag GenBank, FASTA, SnapGene (.dna), EMBL or AB1 files here" in (
        window.item_list.empty_label.text()
    )
    library.new_sequence(INSERTS, "EGFP", EGFP)
    window.refresh_library()
    assert not window.item_list.empty_label.isVisible()
    window.sidebar.select_key("smart:trash")
    assert window.item_list.empty_label.text() == "Trash is empty"


def test_import_needs_a_folder(window, monkeypatch):
    window.sidebar.select_key("smart:recent")
    window.toolbar_actions["import"].trigger()
    assert isinstance(window.active_dialog, QMessageBox)
    assert "folder" in window.active_dialog.text()
