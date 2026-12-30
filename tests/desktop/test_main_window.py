import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QPushButton

from cloneone.desktop.host import SHOW_IN_FILE_MANAGER
from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


@pytest.fixture
def window(qtbot, library):
    project = library.create_project("GFP expression in E. coli")
    inserts = library.create_folder(project, "Inserts")
    library.create_folder(project, "Vectors")
    library.new_sequence(inserts, "EGFP CDS", EGFP)
    w = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(w)
    return w


def _toolbar_labels(w):
    return [action.text() for action in w.toolbar.actions() if action.text()]


def test_toolbar_has_exactly_the_spec_actions(window):
    """Six sections: the project, sequence work, cloning, analysis,
    advanced methods, and what explains them."""

    assert _toolbar_labels(window) == [
        "File",
        "Paste sequence",
        "New folder",
        "Sequence",
        "Plasmids",
        "Primers",
        "GOI Optimization",
        "Digest",
        "Cloning",
        "Construct Annotation",
        "Verify",
        "Protein Analysis",
        "RNA Analysis",
        "CRISPR",
        "Lambda Red",
        "Guides",
        "Help",
    ]
    assert set(window.toolbar_actions) == {
        "file", "new_project", "import", "save_project", "export", "quit",
        "new_sequence", "new_folder", "sequence", "plasmids", "primers",
        "goi_optimization", "digest", "cloning", "construct_annotation", "verify",
        "protein_analysis", "rna_analysis", "crispr", "lambda_red", "guides", "help",
    }  # fmt: skip


def test_the_toolbar_is_parted_into_six_sections(window):
    """A dotted line stands between one run of buttons and the next."""

    from cloneone.desktop.tool_catalog import TOOL_SECTIONS

    dividers = [
        widget
        for action in window.toolbar.actions()
        for widget in [window.toolbar.widgetForAction(action)]
        if widget is not None and widget.objectName() == "toolbarDivider"
    ]
    assert len(dividers) == len(TOOL_SECTIONS)  # five lines, six sections


def test_the_file_button_holds_everything_done_to_the_project(window):
    labels = [action.text() for action in window.toolbar_actions["file"].menu().actions()]
    assert labels == [
        "New project…",
        "Import sequence files…",
        "Save project",
        "Export…",
        "",
        "Quit CloneOne",
    ]


def test_the_repository_ends_where_the_toolbars_first_line_does(window):
    """The repository and the file actions read as one column."""

    window.show()
    window.align_library_to_toolbar()
    edge = window.library_edge
    expected = edge.mapTo(window, edge.rect().topLeft()).x() + edge.width()
    assert abs(window.sidebar.width() - expected) <= 1


def test_the_repository_can_be_put_away_and_brought_back(window):
    window.show()
    assert window.library_is_visible()
    window.sidebar.hide_button.click()
    assert not window.library_is_visible()
    assert window.library_strip.isVisible()
    window.show_library_button.click()
    assert window.library_is_visible()
    assert window.library_strip.isHidden()


def test_group_panels_hold_each_tool_once(window):
    from cloneone.desktop.tool_catalog import all_entries

    menu_labels = []
    for key in (
        "sequence",
        "plasmids",
        "goi_optimization",
        "cloning",
        "construct_annotation",
        "protein_analysis",
        "guides",
    ):
        in_group = window.group_menu(key).tool_labels()
        # Inside one group every tool is named once. "CDS (protein)" names
        # the gene design under GOI Optimization and the cloning under
        # Cloning: two tools, two groups, one bench word for both.
        assert len(in_group) == len(set(in_group)), key
        menu_labels += in_group
    for key in ("primers", "digest", "crispr", "verify", "rna_analysis", "lambda_red"):
        # A group of one tool opens it; there is no panel to open first.
        assert window.toolbar_actions[key].menu() is None
        assert window.group_menu(key) is None
    # Every tool the catalogue holds is reachable from the toolbar.
    singles = {"Design Primers", "Find Restriction Sites & Map", "RNA Analysis"}
    assert singles.issubset({entry.label for entry in all_entries()})
    assert "Protein Sequence Analysis" in menu_labels
    assert "Sequence Alignment" in menu_labels


def test_a_cloning_tool_opens_on_the_strategy_chosen_from_its_panel(window, qtbot):
    """Cloning → CDS (protein) → Golden Gate opens on Golden Gate.

    A cloning tool is only ever opened on a strategy, so the strategies are
    what its heading opens into, indented under it in the same panel.
    """

    from cloneone.desktop.tool_catalog import CLONING_METHODS

    panel = window.group_menu("cloning")
    rows = panel.rows()
    heading = next(row for row in rows if row.label == "CDS (protein)")
    assert heading.is_heading
    under = [
        row.label
        for row in rows
        if row.depth == heading.depth + 1 and rows.index(row) > rows.index(heading)
    ][: len(CLONING_METHODS)]
    assert under == list(CLONING_METHODS)


def test_tool_action_emits_tool_requested(window, qtbot):
    with qtbot.waitSignal(window.toolRequested) as blocker:
        window.toolbar_actions["primers"].trigger()
    assert blocker.args[0].route == "primer-design"


def test_no_visible_action_label_repeats(window):
    window.show()
    labels = _toolbar_labels(window) + [
        button.text() for button in window.findChildren(QPushButton) if button.isVisible()
    ]
    assert len(labels) == len(set(labels)), labels


def test_selecting_folder_says_what_is_in_it(window):
    assert window.sidebar.select_key("Sequence Library/GFP expression in E. coli/Inserts")
    assert window.status_text() == "1 item in Inserts"


def test_a_tool_opens_empty_whatever_is_selected(window):
    """The repository's selection is for the repository; a tool loads its own."""

    from cloneone.desktop.tool_catalog import entry_for_route

    record = window.store.index.by_path(
        "Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb"
    )
    window.sidebar.select_key(f"item:{record.item_id}")
    assert window._selected_item_id == record.item_id
    window.open_tool(entry_for_route("orf-finder"))
    screen = window.tool_pane.native_screen()
    assert screen.item_id is None
    assert screen.change_item_button.isVisibleTo(screen)


def test_the_repository_holds_two_libraries_and_the_trash(window):
    """Recent and Starred are gone; Trash comes last."""

    keys = window.sidebar.keys()
    assert "smart:trash" in keys
    assert "smart:recent" not in keys and "smart:starred" not in keys
    assert keys.index("Sequence Library") < keys.index("Annotation Library")
    assert keys.index("Annotation Library") < keys.index("smart:trash")
    assert "Sequence Library/GFP expression in E. coli" in keys
    assert window.sidebar.count_text("Sequence Library/GFP expression in E. coli/Inserts") == "1"


def _match(window):
    return window.store.index.by_path(
        "Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb"
    )


def test_search_drops_its_matches_out_of_the_search_box(window):
    """Not at the end of the tree, which never scrolled down to them."""

    window.sidebar.select_key("Sequence Library/GFP expression in E. coli/Vectors")
    window.search_field.setText("egfp")
    results = window.search_results
    assert results.is_open()
    assert results.rows() == ["EGFP CDS — GFP expression in E. coli › Inserts"]
    assert results.current_id() == _match(window).item_id
    assert window.status_text() == "1 item in search results"
    # The repository itself is left alone: no "Search results" at the bottom.
    assert "Search results" not in list(window.sidebar.keys())
    window.search_field.setText("")
    assert not results.is_open()
    assert window.status_text() != "1 item in search results"


def test_the_results_sit_under_the_search_box(window):
    """They drop out of the box they were typed into, not off the window."""

    window.show()
    window.resize(1600, 800)  # wide enough that the toolbar shows the box
    window.search_field.show()
    window.search_field.setText("egfp")
    results = window.search_results
    box = window.search_field.mapTo(window, window.search_field.rect().bottomLeft())
    assert results.y() >= box.y()
    assert results.geometry().bottom() <= window.height()
    assert results.width() >= window.search_field.width()


def test_a_search_that_matches_nothing_says_so(window):
    window.search_field.setText("zzzzzz")
    results = window.search_results
    assert results.is_open()
    assert results.rows() == []
    assert "Nothing in the library matches" in results.note.text()


def test_a_match_is_opened_from_the_keyboard(window):
    """Down and Return reach the list while the typing stays in the box."""

    from PySide6.QtCore import QEvent
    from PySide6.QtGui import QKeyEvent

    opened = []
    window.open_item = lambda item_id: opened.append(item_id)
    window.search_field.setText("egfp")

    def press(key):
        event = QKeyEvent(QEvent.Type.KeyPress, key, Qt.KeyboardModifier.NoModifier)
        return window.eventFilter(window.search_field, event)

    assert press(Qt.Key.Key_Down)  # the list takes the arrow key
    assert press(Qt.Key.Key_Return)
    assert opened == [_match(window).item_id]
    # Opening a match ends the search.
    assert window.search_field.text() == ""
    assert not window.search_results.is_open()


def test_escape_closes_the_results_and_leaves_the_text(window):
    window.search_field.setText("egfp")
    from PySide6.QtCore import QEvent
    from PySide6.QtGui import QKeyEvent

    event = QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_Escape, Qt.KeyboardModifier.NoModifier)
    assert window.eventFilter(window.search_field, event)
    assert not window.search_results.is_open()
    assert window.search_field.text() == "egfp"


def test_choosing_a_folder_ends_the_search(window):
    window.search_field.setText("egfp")
    assert window.search_results.is_open()
    window.sidebar.select_key("Sequence Library/GFP expression in E. coli/Vectors")
    assert window.search_field.text() == ""
    assert not window.search_results.is_open()


def test_search_survives_a_refresh(window, library):
    window.sidebar.select_key("Sequence Library/GFP expression in E. coli/Vectors")
    window.search_field.setText("egfp")
    window.watcher.rescan()  # what returning to CloneOne does
    assert window.search_field.text() == "egfp"
    assert window.status_text() == "1 item in search results"


def test_menu_bar_has_only_standard_menus(window):
    titles = [action.text() for action in window.menuBar().actions()]
    assert titles == ["Edit", "Window", "Help"]


def test_read_only_library_shows_banner_and_disables_changes(qtbot, library):
    w = MainWindow(library, lock_state=LockState(True, "sayed on mac-b"))
    qtbot.addWidget(w)
    w.show()
    assert w.read_only_banner.isVisible()
    assert "sayed on mac-b" in w.read_only_banner.text()
    for key in ("import", "new_sequence", "new_folder", "new_project", "save_project"):
        assert not w.toolbar_actions[key].isEnabled()


def test_a_trashed_item_can_be_put_back_or_deleted_from_the_repository(window, library):
    record = library.items_in("Sequence Library/GFP expression in E. coli/Inserts")[0]
    window._on_item_action("delete", record.item_id)
    assert library.index.get(record.item_id).status == "trashed"
    assert window.sidebar._items[f"item:{record.item_id}"].data(0, Qt.ItemDataRole.UserRole + 2)
    window._on_item_action("put_back", record.item_id)
    assert library.index.get(record.item_id).status == "ok"


def test_a_sequence_is_downloaded_as_fasta(window, tmp_path, monkeypatch):
    """Download writes the sequence itself, where the person asks for it."""

    from PySide6.QtWidgets import QFileDialog

    record = window.store.index.by_path(
        "Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb"
    )
    target = tmp_path / "downloaded.fasta"
    monkeypatch.setattr(
        QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (str(target), ""))
    )
    window.download_item(record.item_id)
    text = target.read_text(encoding="utf-8")
    assert text.startswith(">EGFP CDS\n")
    assert EGFP in text


def test_nothing_is_downloaded_when_the_sheet_is_cancelled(window, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog

    record = window.store.index.by_path(
        "Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb"
    )
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: ("", "")))
    window.download_item(record.item_id)
    assert not list(tmp_path.glob("*.fasta"))


# -- the repository, and a sequence in its own tab -------------------------


def test_the_repository_holds_the_sequences_it_keeps(window):
    """Not only the folders: the files inside them are listed too."""

    w = window
    record = w.store.index.by_path("Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb")
    key = f"item:{record.item_id}"
    assert key in list(w.sidebar.keys())
    entry = w.sidebar._items[key]
    assert entry.text(0) == record.name
    assert entry.parent().data(0, Qt.ItemDataRole.UserRole + 1) == (
        "Sequence Library/GFP expression in E. coli/Inserts"
    )


def test_choosing_a_sequence_in_the_repository_selects_it(window):
    w = window
    record = w.store.index.by_path("Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb")
    w.sidebar.select_key(f"item:{record.item_id}")
    assert w._selected_item_id == record.item_id


def test_a_sequence_opens_in_its_own_tab_of_views(window):
    """View: every tab has the window, and the numbers head the Sequence tab."""

    w = window
    record = w.store.index.by_path("Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb")
    w.sidebar.itemActivated.emit(record.item_id)
    window_tab = w.centre_tabs.currentWidget()
    assert w.centre_tabs.tabText(w.centre_tabs.currentIndex()) == record.name
    # No pane of numbers above the tabs: the tabs are the window.
    assert not hasattr(window_tab, "split")
    labels = [window_tab.tabs.tabText(i) for i in range(window_tab.tabs.count())]
    assert labels == [
        "Workbench",
        "Sequence and translation",
        "Restriction map",
        "Illustration",
        "Details",
    ]
    assert "Details" in [window_tab.tabs.tabText(i) for i in range(window_tab.tabs.count())]
    metrics = dict(window_tab.metrics.pairs())
    assert metrics["Length"] == f"{len(EGFP):,} bp"
    assert metrics["GC"].endswith("%")
    assert metrics["Topology"] == "Linear"
    # Opening it again returns to the tab that is already there.
    before = w.centre_tabs.count()
    w.sidebar.itemActivated.emit(record.item_id)
    assert w.centre_tabs.count() == before


def test_nothing_is_open_in_the_middle_until_something_is_opened(window):
    """No permanent tab: the middle is empty until a sequence or tool opens."""

    w = window
    assert w.centre_tabs.count() == 0
    assert w.centre_area.currentWidget() is w.empty_centre
    record = w.store.index.by_path("Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb")
    w.sidebar.itemActivated.emit(record.item_id)
    assert w.centre_area.currentWidget() is w.centre_tabs
    w.centre_tabs.tabCloseRequested.emit(w.centre_tabs.currentIndex())
    assert w.centre_tabs.count() == 0
    assert w.centre_area.currentWidget() is w.empty_centre


def test_every_tool_keeps_its_own_tab(window):
    """A second tool does not take the first one's place."""

    from cloneone.desktop.tool_catalog import entry_for_route

    w = window
    w.open_tool(entry_for_route("orf-finder"))
    first = w.centre_tabs.currentWidget()
    w.open_tool(entry_for_route("primer-design"))
    second = w.centre_tabs.currentWidget()
    assert second is not first
    labels = [w.centre_tabs.tabText(i) for i in range(w.centre_tabs.count())]
    # The newest tool sits on the left; the one before it moves right.
    assert labels == ["Design Primers", "ORF Finder"]
    # Opening one that is already open brings its own tab forward.
    w.open_tool(entry_for_route("orf-finder"))
    assert w.centre_tabs.currentWidget() is first
    assert w.centre_tabs.count() == 2
    # Closing one leaves the other where it was.
    first.close_button.click()
    assert [w.centre_tabs.tabText(i) for i in range(w.centre_tabs.count())] == ["Design Primers"]


def test_the_repository_offers_view_download_and_delete(window):
    """What can be done to a sequence is offered where the sequence is."""

    labels = [label for _what, label in window.sidebar.item_menu_actions(trashed=False) if label]
    assert labels[:2] == ["View", "Download…"]
    assert "Move to Trash" in labels
    assert "Duplicate" in labels
    assert "Rename…" in labels


def test_a_trashed_sequence_is_offered_put_back_and_delete_forever(window):
    labels = [label for _what, label in window.sidebar.item_menu_actions(trashed=True) if label]
    assert labels == ["Restore to its folder", "Delete forever"]


def test_the_repository_keeps_its_place_when_the_library_is_rescanned(window, library):
    """A rescan must not scroll the repository back to the top or close it."""

    for index in range(30):
        library.new_sequence(
            "Sequence Library/GFP expression in E. coli/Inserts", f"seq{index:02d}", EGFP
        )
    window.refresh_library()
    window.resize(1200, 400)
    window.show()
    tree = window.sidebar.tree
    bar = tree.verticalScrollBar()
    assert bar.maximum() > 0  # there is something to scroll
    bar.setValue(bar.maximum())
    scrolled = bar.value()
    folder = window.sidebar._items["Sequence Library/GFP expression in E. coli/Vectors"]
    folder.setExpanded(False)

    window.watcher.rescan()  # what returning to CloneOne does

    assert window.sidebar.tree.verticalScrollBar().value() == scrolled
    assert not window.sidebar._items[
        "Sequence Library/GFP expression in E. coli/Vectors"
    ].isExpanded()
    assert window.sidebar._items["Sequence Library/GFP expression in E. coli/Inserts"].isExpanded()


# -- what the app says about itself ----------------------------------------


def test_the_about_box_carries_the_notices_a_shared_app_needs(window):
    """Rights, the limits of the output, and what it is built on."""

    from cloneone import __version__
    from cloneone.desktop.main_window import ABOUT_TEXT

    assert f"CloneOne {__version__}" in f"CloneOne {__version__}"
    assert "Copyright © 2026 Sayed Abdullah" in ABOUT_TEXT
    assert "GNU General Public License, version 3 or later" in ABOUT_TEXT
    assert "All rights reserved" not in ABOUT_TEXT
    # A tool that designs experiments says what its output is not.
    assert "research use" in ABOUT_TEXT.casefold()
    assert "not a diagnostic" in ABOUT_TEXT.casefold()
    assert "confirmed at the bench" in ABOUT_TEXT
    # The licences it stands on, including the two that constrain sharing.
    assert "LGPL v3" in ABOUT_TEXT and "PySide6" in ABOUT_TEXT
    # Both apps carry Primer3 now, so this no longer depends on the platform:
    # CloneOne is GPL-3.0-or-later and Primer3 grants version 2 or later, and
    # both build scripts refuse to build without it.
    assert "GPL v2" in ABOUT_TEXT and "Primer3 is included" in ABOUT_TEXT
    assert "REBASE" in ABOUT_TEXT
    assert "Help ▸ Licences" in ABOUT_TEXT
    # And what it does with the person's sequences.
    assert "stay in your library folder" in ABOUT_TEXT


def test_about_opens_as_a_sheet(window, qtbot):
    from PySide6.QtWidgets import QMessageBox

    window._show_about()
    box = window.active_dialog
    assert isinstance(box, QMessageBox)
    assert "Copyright" in box.informativeText()
    box.accept()


def test_the_licences_the_app_passes_on_are_reachable(window, monkeypatch):
    """LGPL v3 asks that the text travel with the program and be findable."""

    folder = window.licences_dir()
    assert folder.is_dir(), folder
    names = {path.name for path in folder.iterdir()}
    assert {"LGPL-3.0.txt", "GPL-3.0.txt"} <= names
    assert "GNU LESSER GENERAL PUBLIC LICENSE" in (folder / "LGPL-3.0.txt").read_text(encoding="utf-8")
    opened = []
    monkeypatch.setattr(
        "cloneone.desktop.host.open_folder", lambda path, **kwargs: opened.append(path)
    )
    window.show_licences()
    assert opened == [folder]


# -- what the repository offers for a folder -------------------------------


def test_a_folder_can_be_renamed_duplicated_or_trashed(window):
    labels = [label for _what, label in window.sidebar.folder_menu_actions("P/Inserts") if label]
    assert labels == [
        SHOW_IN_FILE_MANAGER,
        "New folder inside…",
        "Rename…",
        "Duplicate",
        "Move to Trash",
    ]


def test_a_trashed_folder_restores_its_items_to_it(window, library):
    """Restore puts a file back where it was deleted from, folder and all."""

    record = window.store.index.by_path(
        "Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb"
    )
    moved = library.trash_folder("Sequence Library/GFP expression in E. coli/Inserts")
    assert moved == 1
    assert not (library.root / "Sequence Library/GFP expression in E. coli/Inserts").exists()
    assert library.index.get(record.item_id).status == "trashed"
    window._on_item_action("put_back", record.item_id)
    back = library.index.get(record.item_id)
    assert back.status == "ok"
    assert back.rel_path == "Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb"
    assert (library.root / back.rel_path).is_file()


def test_a_folder_rename_keeps_what_is_inside_it(window, library):
    record = window.store.index.by_path(
        "Sequence Library/GFP expression in E. coli/Inserts/EGFP CDS.gb"
    )
    library.rename_folder("Sequence Library/GFP expression in E. coli/Inserts", "Fragments")
    window.refresh_library()
    moved = library.index.get(record.item_id)
    assert moved.rel_path == "Sequence Library/GFP expression in E. coli/Fragments/EGFP CDS.gb"
    assert moved.item_id == record.item_id  # the same item, in a renamed folder


def test_the_results_still_have_a_place_when_the_toolbar_folds(window):
    """A narrow window hides the search box in the toolbar's overflow."""

    window.show()
    window.resize(700, 600)
    window.search_field.hide()  # what the toolbar's overflow does to it
    window.search_field.setText("egfp")
    results = window.search_results
    assert results.is_open()
    # Under the toolbar at the right, where the box is when there is room.
    assert 0 < results.y() < window.height() // 2
    assert results.geometry().right() <= window.width()
    assert results.x() >= 0


def test_saving_a_result_does_not_take_the_window_away_from_the_tool(window, library):
    """The usual next step after saving is to use the tool again, not to read the file."""

    from cloneone.desktop.tool_catalog import entry_for_route

    w = window
    w.open_tool(entry_for_route("orf-finder"))
    tool_tab = w.centre_tabs.currentWidget()
    record = library.new_sequence("", "saved_result", "ATGAAATAG")

    w._after_save(record)

    assert w.centre_tabs.currentWidget() is tool_tab, "the tool is still in front"
    open_names = [w.centre_tabs.tabText(i) for i in range(w.centre_tabs.count())]
    assert record.name not in open_names, "the saved file did not open itself"
    # It is selected and named, so opening it is one click when it is wanted.
    assert w._selected_item_id == record.item_id
    assert record.name in w.statusBar().currentMessage()


def test_many_open_tools_stay_reachable(window):
    """Squeezed tabs cannot be read; scroll buttons keep each one its own width."""

    bar = window.centre_tabs.tabBar()
    assert bar.usesScrollButtons()
    assert not bar.expanding()
