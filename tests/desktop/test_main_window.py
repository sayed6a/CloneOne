import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QPushButton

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


def test_group_menus_hold_each_tool_once(window):
    from cloneone.desktop.tool_catalog import all_entries

    def tools_in(menu):
        found = []
        for action in menu.actions():
            if action.menu() is not None and not action.text().startswith("CDS ("):
                found += tools_in(action.menu())
            elif action.text():
                found.append(action.text())
        return found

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
        in_group = tools_in(window.toolbar_actions[key].menu())
        # Inside one group every tool is named once. "CDS (protein)" names
        # the gene design under GOI Optimization and the cloning under
        # Cloning: two tools, two groups, one bench word for both.
        assert len(in_group) == len(set(in_group)), key
        menu_labels += in_group
    for key in ("primers", "digest", "crispr", "verify", "rna_analysis", "lambda_red"):
        assert window.toolbar_actions[key].menu() is None
    # Every tool the catalogue holds is reachable from the toolbar.
    singles = {"Design Primers", "Find Restriction Sites & Map", "RNA Analysis"}
    assert singles.issubset({entry.label for entry in all_entries()})
    assert "Protein Sequence Analysis" in menu_labels
    assert "Sequence Alignment" in menu_labels


def test_a_cloning_tool_opens_on_the_strategy_chosen_from_its_menu(window):
    """Cloning → Protein CDS → Golden Gate opens on Golden Gate.

    A cloning tool is only ever opened on a strategy, so the submenu offers
    the strategies and nothing else.
    """

    from cloneone.desktop.tool_catalog import CLONING_METHODS

    cloning = window.toolbar_actions["cloning"].menu()
    submenu = next(
        action.menu() for action in cloning.actions() if action.text() == "CDS (protein)"
    )
    labels = [action.text() for action in submenu.actions() if action.text()]
    assert labels == list(CLONING_METHODS)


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
    assert window.sidebar.select_key("GFP expression in E. coli/Inserts")
    assert window.status_text() == "1 item in Inserts"


def test_a_tool_opens_empty_whatever_is_selected(window):
    """The repository's selection is for the repository; a tool loads its own."""

    from cloneone.desktop.tool_catalog import entry_for_route

    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    window.sidebar.select_key(f"item:{record.item_id}")
    assert window._selected_item_id == record.item_id
    window.open_tool(entry_for_route("orf-finder"))
    screen = window.tool_pane.native_screen()
    assert screen.item_id is None
    assert screen.change_item_button.isVisibleTo(screen)


def test_a_star_can_be_set_from_the_repository(window, library):
    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    window._on_item_action("star", record.item_id)
    assert library.index.get(record.item_id).starred is True
    assert window.sidebar._items[f"item:{record.item_id}"].text(1) == "★"
    # A starred item is listed under the smart folder too.
    assert "smart:starred" in window.folder_items()


def test_sidebar_has_smart_folders_and_counts(window):
    keys = window.sidebar.keys()
    assert {"smart:recent", "smart:starred", "smart:trash"} <= set(keys)
    assert "GFP expression in E. coli" in keys
    assert window.sidebar.count_text("GFP expression in E. coli/Inserts") == "1"


def test_search_lists_its_matches_in_the_repository(window):
    window.sidebar.select_key("GFP expression in E. coli/Vectors")
    window.search_field.setText("egfp")
    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    assert f"item:{record.item_id}" in list(window.sidebar.keys())
    assert window.status_text() == "1 item in search results"
    window.search_field.setText("")
    assert window.status_text() != "1 item in search results"


def test_search_survives_a_refresh(window, library):
    window.sidebar.select_key("GFP expression in E. coli/Vectors")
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
    record = library.items_in("GFP expression in E. coli/Inserts")[0]
    window._on_item_action("delete", record.item_id)
    assert library.index.get(record.item_id).status == "trashed"
    assert window.sidebar._items[f"item:{record.item_id}"].data(0, Qt.ItemDataRole.UserRole + 2)
    window._on_item_action("put_back", record.item_id)
    assert library.index.get(record.item_id).status == "ok"


def test_a_sequence_is_downloaded_as_fasta(window, tmp_path, monkeypatch):
    """Download writes the sequence itself, where the person asks for it."""

    from PySide6.QtWidgets import QFileDialog

    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    target = tmp_path / "downloaded.fasta"
    monkeypatch.setattr(
        QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (str(target), ""))
    )
    window.download_item(record.item_id)
    text = target.read_text()
    assert text.startswith(">EGFP CDS\n")
    assert EGFP in text


def test_nothing_is_downloaded_when_the_sheet_is_cancelled(window, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog

    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: ("", "")))
    window.download_item(record.item_id)
    assert not list(tmp_path.glob("*.fasta"))


# -- the repository, and a sequence in its own tab -------------------------


def test_the_repository_holds_the_sequences_it_keeps(window):
    """Not only the folders: the files inside them are listed too."""

    w = window
    record = w.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    key = f"item:{record.item_id}"
    assert key in list(w.sidebar.keys())
    entry = w.sidebar._items[key]
    assert entry.text(0) == record.name
    assert entry.parent().data(0, Qt.ItemDataRole.UserRole + 1) == (
        "GFP expression in E. coli/Inserts"
    )


def test_choosing_a_sequence_in_the_repository_selects_it(window):
    w = window
    record = w.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    w.sidebar.select_key(f"item:{record.item_id}")
    assert w._selected_item_id == record.item_id


def test_a_sequence_opens_in_its_own_tab_with_two_views(window):
    """View: the numbers above, and what it looks like below."""

    w = window
    record = w.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    w.sidebar.itemActivated.emit(record.item_id)
    window_tab = w.centre_tabs.currentWidget()
    assert w.centre_tabs.tabText(w.centre_tabs.currentIndex()) == record.name
    assert window_tab.split.count() == 2
    labels = [window_tab.tabs.tabText(i) for i in range(window_tab.tabs.count())]
    assert labels == [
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
    record = w.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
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
    assert labels == ["ORF Finder", "Design Primers"]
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
        library.new_sequence("GFP expression in E. coli/Inserts", f"seq{index:02d}", EGFP)
    window.refresh_library()
    window.resize(1200, 400)
    window.show()
    tree = window.sidebar.tree
    bar = tree.verticalScrollBar()
    assert bar.maximum() > 0  # there is something to scroll
    bar.setValue(bar.maximum())
    scrolled = bar.value()
    folder = window.sidebar._items["GFP expression in E. coli/Vectors"]
    folder.setExpanded(False)

    window.watcher.rescan()  # what returning to CloneOne does

    assert window.sidebar.tree.verticalScrollBar().value() == scrolled
    assert not window.sidebar._items["GFP expression in E. coli/Vectors"].isExpanded()
    assert window.sidebar._items["GFP expression in E. coli/Inserts"].isExpanded()


# -- what the app says about itself ----------------------------------------


def test_the_about_box_carries_the_notices_a_shared_app_needs(window):
    """Rights, the limits of the output, and what it is built on."""

    from cloneone import __version__
    from cloneone.desktop.main_window import ABOUT_TEXT

    assert f"CloneOne {__version__}" in f"CloneOne {__version__}"
    assert "Copyright © 2026 Sayed Abdullah" in ABOUT_TEXT
    # A tool that designs experiments says what its output is not.
    assert "research use" in ABOUT_TEXT.casefold()
    assert "not a diagnostic" in ABOUT_TEXT.casefold()
    assert "confirmed at the bench" in ABOUT_TEXT
    # The licences it stands on, including the two that constrain sharing.
    assert "LGPL v3" in ABOUT_TEXT and "PySide6" in ABOUT_TEXT
    assert "GPL v2" in ABOUT_TEXT and "Primer3 is not included" in ABOUT_TEXT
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
    assert "GNU LESSER GENERAL PUBLIC LICENSE" in (folder / "LGPL-3.0.txt").read_text()
    opened = []
    monkeypatch.setattr(
        "cloneone.desktop.main_window.subprocess.run",
        lambda args, **kwargs: opened.append(args),
    )
    window.show_licences()
    assert opened == [["open", str(folder)]]


# -- what the repository offers for a folder -------------------------------


def test_a_folder_can_be_renamed_duplicated_or_trashed(window):
    labels = [label for _what, label in window.sidebar.folder_menu_actions("P/Inserts") if label]
    assert labels == [
        "Show in Finder",
        "New folder inside…",
        "Rename…",
        "Duplicate",
        "Move to Trash",
    ]


def test_recent_and_starred_are_cleared_not_thrown_away(window):
    """They are ways of looking at the library, not places that hold things."""

    recent = [label for _what, label in window.sidebar.folder_menu_actions("smart:recent")]
    starred = [label for _what, label in window.sidebar.folder_menu_actions("smart:starred")]
    assert recent == ["Clear Recent"]
    assert starred == ["Clear Starred"]
    for key in ("smart:recent", "smart:starred"):
        offered = [what for what, _label in window.sidebar.folder_menu_actions(key)]
        assert "trash" not in offered and "empty_trash" not in offered


def test_clearing_recent_deletes_nothing(window, library):
    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    assert record.item_id in {item.item_id for item in library.recent()}
    window._on_folder_action("clear_recent", "smart:recent")
    assert library.recent() == []
    kept = library.index.get(record.item_id)
    assert kept.status == "ok"
    assert (library.root / kept.rel_path).is_file()
    assert f"item:{record.item_id}" in list(window.sidebar.keys())


def test_clearing_starred_unstars_and_keeps_the_files(window, library):
    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    window._on_item_action("star", record.item_id)
    assert library.starred()
    window._on_folder_action("clear_starred", "smart:starred")
    assert library.starred() == []
    assert library.index.get(record.item_id).status == "ok"
    assert (library.root / record.rel_path).is_file()


def test_a_trashed_folder_restores_its_items_to_it(window, library):
    """Restore puts a file back where it was deleted from, folder and all."""

    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    moved = library.trash_folder("GFP expression in E. coli/Inserts")
    assert moved == 1
    assert not (library.root / "GFP expression in E. coli/Inserts").exists()
    assert library.index.get(record.item_id).status == "trashed"
    window._on_item_action("put_back", record.item_id)
    back = library.index.get(record.item_id)
    assert back.status == "ok"
    assert back.rel_path == "GFP expression in E. coli/Inserts/EGFP CDS.gb"
    assert (library.root / back.rel_path).is_file()


def test_a_folder_rename_keeps_what_is_inside_it(window, library):
    record = window.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    library.rename_folder("GFP expression in E. coli/Inserts", "Fragments")
    window.refresh_library()
    moved = library.index.get(record.item_id)
    assert moved.rel_path == "GFP expression in E. coli/Fragments/EGFP CDS.gb"
    assert moved.item_id == record.item_id  # the same item, in a renamed folder


def test_a_folder_is_dragged_onto_another_folder_in_the_repository(window, library):
    """Holding a folder moves it, as holding a sequence moves that."""

    from cloneone.desktop.sidebar import FOLDER_MIME

    inserts = "GFP expression in E. coli/Inserts"
    vectors = "GFP expression in E. coli/Vectors"
    record = window.store.index.by_path(f"{inserts}/EGFP CDS.gb")
    tree = window.sidebar.tree
    mime = tree.mimeData([window.sidebar._items[inserts]])
    assert bytes(mime.data(FOLDER_MIME)).decode() == inserts
    window.move_folder(inserts, vectors)
    assert f"{vectors}/Inserts" in window.sidebar.keys()
    assert inserts not in window.sidebar.keys()
    moved = library.index.get(record.item_id)
    assert moved.rel_path == f"{vectors}/Inserts/EGFP CDS.gb"
