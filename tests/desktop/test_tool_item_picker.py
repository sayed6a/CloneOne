"""Choosing a different library item from inside a tool screen."""

import pytest
from PySide6.QtCore import Qt

from cloneone.desktop.tools.item_picker import ItemPickerDialog, choosable_items

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


@pytest.fixture
def filled(library, write_genbank):
    project = library.create_project("P")
    inserts = library.create_folder(project, "Inserts")
    write_genbank(library.root / inserts / "EGFP.gb", EGFP)
    write_genbank(library.root / inserts / "KanR.gb", EGFP[:60])
    (library.root / inserts / "notes.png").write_bytes(b"\x89PNG\r\n\x1a\n not an image")
    (library.root / inserts / "broken.gb").write_text("LOCUS nonsense\n")
    library.scan()
    return library


def test_only_readable_sequence_items_can_be_chosen(filled):
    labels = [label for _id, label in choosable_items(filled)]
    assert [label.split(" — ")[0] for label in labels] == ["EGFP", "KanR"]
    assert all("P › Inserts" in label for label in labels)


def test_the_dialog_lists_them_and_returns_the_chosen_one(qtbot, filled):
    dialog = ItemPickerDialog(filled)
    qtbot.addWidget(dialog)
    assert [label.split(" — ")[0] for label in dialog.labels()] == ["EGFP", "KanR"]
    dialog.list.setCurrentRow(1)
    dialog.accept()
    assert dialog.chosen_id == filled.index.by_path("Sequence Library/P/Inserts/KanR.gb").item_id


def test_the_search_narrows_the_list(qtbot, filled):
    dialog = ItemPickerDialog(filled)
    qtbot.addWidget(dialog)
    dialog.search_field.setText("kan")
    assert [label.split(" — ")[0] for label in dialog.visible_labels()] == ["KanR"]
    dialog.search_field.setText("")
    assert len(dialog.visible_labels()) == 2


def test_an_empty_library_explains_how_to_add_items(qtbot, library):
    dialog = ItemPickerDialog(library)
    qtbot.addWidget(dialog)
    assert dialog.labels() == []
    assert dialog.empty_label.isVisibleTo(dialog)
    assert "Add them with Import" in dialog.empty_label.text()


def test_the_picker_is_not_a_macos_sheet(qtbot, filled):
    dialog = ItemPickerDialog(filled)
    qtbot.addWidget(dialog)
    kind = dialog.windowFlags() & Qt.WindowType.WindowType_Mask
    assert kind == Qt.WindowType.Dialog, kind
