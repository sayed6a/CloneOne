"""Choosing a different library item from inside a tool screen."""

import pytest
from PySide6.QtCore import Qt

from cloneone.desktop.tools.item_picker import (
    ALL_FOLDERS,
    ItemPickerDialog,
    choosable_entries,
    choosable_items,
)

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


@pytest.fixture
def filled(library, write_genbank):
    project = library.create_project("P")
    inserts = library.create_folder(project, "Inserts")
    write_genbank(library.root / inserts / "EGFP.gb", EGFP)
    write_genbank(library.root / inserts / "KanR.gb", EGFP[:60])
    (library.root / inserts / "notes.png").write_bytes(b"\x89PNG\r\n\x1a\n not an image")
    (library.root / inserts / "broken.gb").write_text("LOCUS nonsense\n", encoding="utf-8")
    library.scan()
    return library


def test_only_readable_sequence_items_can_be_chosen(filled):
    """A file is offered by its name; where it sits comes back separately."""

    assert [name for _id, name in choosable_items(filled)] == ["EGFP", "KanR"]
    assert all(
        folder == "Sequence Library/P/Inserts" for _id, _n, folder in choosable_entries(filled)
    )


def test_the_dialog_lists_them_and_returns_the_chosen_one(qtbot, filled):
    dialog = ItemPickerDialog(filled)
    qtbot.addWidget(dialog)
    assert dialog.labels() == ["EGFP", "KanR"]
    dialog.list.setCurrentRow(1)
    dialog.accept()
    assert dialog.chosen_id == filled.index.by_path("Sequence Library/P/Inserts/KanR.gb").item_id


def test_the_search_narrows_the_list(qtbot, filled):
    dialog = ItemPickerDialog(filled)
    qtbot.addWidget(dialog)
    dialog.search_field.setText("kan")
    assert dialog.visible_labels() == ["KanR"]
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


# -- the folder tree, and the sequence files inside it ---------------------


@pytest.fixture
def two_projects(library, write_genbank):
    """Two projects, each with its own folder of sequences, and some noise."""

    first = library.create_project("First")
    inserts = library.create_folder(first, "Inserts")
    vectors = library.create_folder(first, "Vectors")
    second = library.create_project("Second")
    other = library.create_folder(second, "Genes")
    write_genbank(library.root / inserts / "EGFP.gb", EGFP)
    write_genbank(library.root / vectors / "pUC19.gb", EGFP[:60])
    write_genbank(library.root / other / "KanR.gb", EGFP[:48])
    (library.root / inserts / "plate.csv").write_text("a,b\n1,2\n", encoding="utf-8")
    (library.root / inserts / "gel.png").write_bytes(b"\x89PNG\r\n\x1a\n")
    library.scan()
    return library


def _folders(dialog):
    names = []

    def walk(entry):
        names.append(entry.text(0))
        for index in range(entry.childCount()):
            walk(entry.child(index))

    for index in range(dialog.folders.topLevelItemCount()):
        walk(dialog.folders.topLevelItem(index))
    return names


def test_the_folders_of_the_repository_come_first(qtbot, two_projects):
    """A sequence is chosen where it lives, not out of one long list."""

    dialog = ItemPickerDialog(two_projects)
    qtbot.addWidget(dialog)
    names = _folders(dialog)
    assert names[0] == "All folders (3)"
    assert "Inserts (1)" in names
    assert "Vectors (1)" in names
    assert "Genes (1)" in names
    # A folder holding nothing this tool can read is not offered at all.
    assert not any(name.startswith("Trash") for name in names)


def test_choosing_a_folder_narrows_the_list_to_what_is_in_it(qtbot, two_projects):
    dialog = ItemPickerDialog(two_projects)
    qtbot.addWidget(dialog)
    assert len(dialog.labels()) == 3
    assert dialog.select_folder("Sequence Library/First")
    assert sorted(dialog.labels()) == ["EGFP", "pUC19"]
    assert dialog.select_folder("Sequence Library/First/Vectors")
    assert dialog.labels() == ["pUC19"]
    dialog.accept()
    assert (
        dialog.chosen_id
        == two_projects.index.by_path("Sequence Library/First/Vectors/pUC19.gb").item_id
    )


def test_only_sequence_files_are_offered_anywhere(qtbot, two_projects):
    """A CSV or an image is never something to clone, so it is never listed."""

    dialog = ItemPickerDialog(two_projects)
    qtbot.addWidget(dialog)
    assert dialog.select_folder("Sequence Library/First/Inserts")
    assert dialog.labels() == ["EGFP"]


def test_a_search_that_misses_in_this_folder_says_where_it_hits(qtbot, two_projects):
    dialog = ItemPickerDialog(two_projects)
    qtbot.addWidget(dialog)
    assert dialog.select_folder("Sequence Library/First/Vectors")
    dialog.search_field.setText("kanr")
    assert dialog.visible_labels() == []
    assert "choose All folders" in dialog.folder_note.text()
    assert not dialog.open_button.isEnabled()


def test_a_row_is_the_file_name_alone(qtbot, two_projects):
    """The tree on the left says where a file is; the row says what it is."""

    dialog = ItemPickerDialog(two_projects)
    qtbot.addWidget(dialog)
    assert sorted(dialog.labels()) == ["EGFP", "KanR", "pUC19"]
    assert all("—" not in label and "›" not in label for label in dialog.labels())
    # Where it sits is still there, on the row's tooltip.
    tooltips = {dialog.list.item(row).toolTip() for row in range(dialog.list.count())}
    assert tooltips == {"First › Inserts", "First › Vectors", "Second › Genes"}


def test_the_search_still_reaches_the_folder_a_file_is_in(qtbot, two_projects):
    """The path left the row, not the search."""

    dialog = ItemPickerDialog(two_projects)
    qtbot.addWidget(dialog)
    dialog.search_field.setText("vectors")
    assert dialog.visible_labels() == ["pUC19"]
    dialog.search_field.setText("second")
    assert dialog.visible_labels() == ["KanR"]


def test_the_folder_is_drawn_only_in_the_all_folders_view(qtbot, two_projects):
    """Inside a folder the tree says where you are; across all of them it cannot."""

    from cloneone.desktop.tools.item_picker import FOLDER_TEXT_ROLE

    dialog = ItemPickerDialog(two_projects)
    qtbot.addWidget(dialog)

    def folders_drawn():
        return [dialog.list.item(row).data(FOLDER_TEXT_ROLE) for row in range(dialog.list.count())]

    assert sorted(folders_drawn()) == ["First › Inserts", "First › Vectors", "Second › Genes"]
    assert dialog.select_folder("Sequence Library/First/Vectors")
    assert folders_drawn() == [None]
    dialog.select_folder(ALL_FOLDERS)
    assert all(folders_drawn())
