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
    assert _toolbar_labels(window) == [
        "Import",
        "New sequence",
        "New folder",
        "Sequence",
        "Primers",
        "Digest",
        "Plasmids",
        "Cloning",
        "CRISPR",
        "Eukaryotic",
        "Verify",
        "Guides",
    ]
    assert set(window.toolbar_actions) == {
        "import", "new_sequence", "new_folder", "sequence", "primers", "digest", "plasmids",
        "cloning", "crispr", "eukaryotic", "verify", "guides",
    }  # fmt: skip


def test_group_menus_hold_each_tool_once(window):
    menu_labels = []
    for key in ("sequence", "plasmids", "cloning", "eukaryotic", "guides"):
        menu_labels += [a.text() for a in window.toolbar_actions[key].menu().actions()]
    for key in ("primers", "digest", "crispr", "verify"):
        assert window.toolbar_actions[key].menu() is None
    # 16 in menus and 4 single-tool buttons. The two optimization tools are
    # their own tools in the Sequence group, ahead of the cloning they feed.
    assert len(menu_labels) == len(set(menu_labels)) == 16
    assert "GOI Optimization" in menu_labels
    assert "RNA Gene Optimization" in menu_labels


def test_a_cloning_tool_opens_on_the_strategy_chosen_from_its_menu(window):
    """Cloning → Protein CDS → Golden Gate opens on Golden Gate.

    A cloning tool is only ever opened on a strategy, so the submenu offers
    the strategies and nothing else.
    """

    from cloneone.desktop.tool_catalog import CLONING_METHODS

    cloning = window.toolbar_actions["cloning"].menu()
    submenu = next(action.menu() for action in cloning.actions() if action.text() == "Protein CDS")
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


def test_selecting_folder_lists_its_items(window):
    assert window.sidebar.select_key("GFP expression in E. coli/Inserts")
    model = window.item_list.model
    assert model.rowCount() == 1
    assert model.record_at(0).name == "EGFP CDS"
    assert window.item_list.title_label.text() == "Inserts"
    assert window.status_text() == "1 item in Inserts"


def test_item_selection_emits_item_id(window, qtbot):
    window.sidebar.select_key("GFP expression in E. coli/Inserts")
    record = window.item_list.model.record_at(0)
    with qtbot.waitSignal(window.item_list.itemSelected) as blocker:
        window.item_list.table.selectRow(0)
    assert blocker.args == [record.item_id]


def test_selecting_item_shows_it_in_viewer(window, qtbot):
    window.sidebar.select_key("GFP expression in E. coli/Inserts")
    record = window.item_list.model.record_at(0)
    window.item_list.table.selectRow(0)
    qtbot.waitUntil(lambda: window.viewer.loaded_item_id == record.item_id, timeout=5000)
    assert window.viewer_area.currentWidget() is window.viewer
    assert window.viewer.name_label.text() == "EGFP CDS"


def test_star_column_toggles_star(window, library):
    window.sidebar.select_key("GFP expression in E. coli/Inserts")
    record = window.item_list.model.record_at(0)
    index = window.item_list.proxy.index(0, 0)
    window.item_list.table.clicked.emit(index)
    assert library.index.get(record.item_id).starred is True
    window.sidebar.select_key("smart:starred")
    assert window.item_list.model.rowCount() == 1


def test_sidebar_has_smart_folders_and_counts(window):
    keys = window.sidebar.keys()
    assert {"smart:recent", "smart:starred", "smart:trash"} <= set(keys)
    assert "GFP expression in E. coli" in keys
    assert window.sidebar.count_text("GFP expression in E. coli/Inserts") == "1"


def test_search_field_lists_matches_from_all_folders(window):
    window.sidebar.select_key("GFP expression in E. coli/Vectors")
    window.search_field.setText("egfp")
    assert window.item_list.model.rowCount() == 1
    assert window.item_list.title_label.text() == "Search results"
    window.search_field.setText("")
    assert window.item_list.title_label.text() == "Vectors"


def test_search_survives_a_refresh_and_a_star_click(window, library):
    window.sidebar.select_key("GFP expression in E. coli/Vectors")
    window.search_field.setText("egfp")
    window.watcher.rescan()  # what returning to CloneOne does
    assert window.search_field.text() == "egfp"
    assert window.item_list.title_label.text() == "Search results"
    window.item_list.table.clicked.emit(window.item_list.proxy.index(0, 0))
    assert window.search_field.text() == "egfp"
    assert window.item_list.title_label.text() == "Search results"
    assert window.item_list.model.record_at(0).starred


def test_selection_survives_a_refresh_without_reloading_the_viewer(window, library, qtbot):
    library.new_sequence("GFP expression in E. coli/Inserts", "EGFP short", EGFP[:60])
    window.refresh_library()
    window.sidebar.select_key("GFP expression in E. coli/Inserts")
    window.item_list.table.selectAll()
    before = sorted(window.item_list.selected_ids())
    assert len(before) == 2
    with qtbot.assertNotEmitted(window.item_list.itemSelected):
        window.watcher.rescan()
    assert sorted(window.item_list.selected_ids()) == before


def test_menu_bar_has_only_standard_menus(window):
    titles = [action.text() for action in window.menuBar().actions()]
    assert titles == ["Edit", "Window", "Help"]


def test_read_only_library_shows_banner_and_disables_changes(qtbot, library):
    w = MainWindow(library, lock_state=LockState(True, "sayed on mac-b"))
    qtbot.addWidget(w)
    w.show()
    assert w.read_only_banner.isVisible()
    assert "sayed on mac-b" in w.read_only_banner.text()
    for key in ("import", "new_sequence", "new_folder"):
        assert not w.toolbar_actions[key].isEnabled()
    assert not w.sidebar.new_project_button.isEnabled()


def test_trash_view_shows_put_back_and_empty_only_there(window, library):
    record = library.items_in("GFP expression in E. coli/Inserts")[0]
    library.trash_items([record.item_id])
    window.refresh_library()
    window.show()
    window.sidebar.select_key("smart:trash")
    assert window.item_list.put_back_button.isVisible()
    assert window.item_list.empty_trash_button.isVisible()
    window.sidebar.select_key("GFP expression in E. coli/Inserts")
    assert not window.item_list.put_back_button.isVisible()


def test_context_menu_actions(window):
    window.sidebar.select_key("GFP expression in E. coli/Inserts")
    assert [a.text() for a in window.item_list.context_actions()] == [
        "Rename…",
        "Duplicate",
        "Move to Trash",
    ]


def test_window_keeps_light_selection_colour(window):
    assert "#145DA0" in window.styleSheet() or "#145DA0" in window.item_list.table.styleSheet()
    assert (
        window.item_list.table.selectionBehavior()
        == window.item_list.table.SelectionBehavior.SelectRows
    )
    assert window.sidebar.tree.focusPolicy() != Qt.NoFocus


def test_a_failed_rescan_is_shown_and_cleared_by_the_next_one(window):
    def unavailable(*_args, **_kwargs):
        raise FileNotFoundError("The library folder ~/Lib is not available.")

    window.store.scan = unavailable
    try:
        window.watcher.rescan()
        assert window.problem_banner.isVisibleTo(window)
        assert "not available" in window.problem_banner.text()
    finally:
        del window.store.scan
    window.watcher.rescan()
    assert not window.problem_banner.isVisibleTo(window)


def test_tool_group_buttons_show_no_menu_arrow(window, qtbot):
    from PySide6.QtWidgets import QToolButton

    window.show()
    qtbot.waitExposed(window)
    for key in ("sequence", "plasmids", "cloning", "eukaryotic", "guides"):
        button = window.toolbar.widgetForAction(window.toolbar_actions[key])
        plain = QToolButton(window.toolbar)
        plain.setIcon(button.icon())
        plain.setText(button.text())
        plain.setIconSize(button.iconSize())
        plain.setToolButtonStyle(button.toolButtonStyle())
        plain.setAutoRaise(button.autoRaise())
        plain.resize(button.size())
        assert button.grab().toImage() == plain.grab().toImage(), key
        plain.deleteLater()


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


def test_choosing_a_sequence_in_the_repository_shows_it(window):
    w = window
    record = w.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    w.sidebar.select_key(f"item:{record.item_id}")
    assert w.viewer.current_item_id == record.item_id


def test_a_sequence_opens_in_its_own_tab_with_two_views(window):
    """View: the numbers above, and what it looks like below."""

    w = window
    record = w.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    w.sidebar.itemActivated.emit(record.item_id)
    window_tab = w.centre_tabs.currentWidget()
    assert w.centre_tabs.tabText(w.centre_tabs.currentIndex()) == record.name
    assert window_tab.split.count() == 2
    labels = [window_tab.tabs.tabText(i) for i in range(window_tab.tabs.count())]
    assert labels == ["Sequence and translation", "Restriction map", "Illustration"]
    metrics = dict(window_tab.metrics.pairs())
    assert metrics["Length"] == f"{len(EGFP):,} bp"
    assert metrics["GC"].endswith("%")
    assert metrics["Topology"] == "Linear"
    # Opening it again returns to the tab that is already there.
    before = w.centre_tabs.count()
    w.sidebar.itemActivated.emit(record.item_id)
    assert w.centre_tabs.count() == before


def test_a_sequence_tab_can_be_closed_but_the_library_cannot(window):
    w = window
    record = w.store.index.by_path("GFP expression in E. coli/Inserts/EGFP CDS.gb")
    w.sidebar.itemActivated.emit(record.item_id)
    index = w.centre_tabs.currentIndex()
    w.centre_tabs.tabCloseRequested.emit(index)
    assert w.centre_tabs.count() == 1
    assert w.centre_tabs.currentWidget() is w.center_splitter
    w.centre_tabs.tabCloseRequested.emit(0)  # the library tab stays
    assert w.centre_tabs.count() == 1
