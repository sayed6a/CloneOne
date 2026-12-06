"""The panel a toolbar group opens, and the toolbar that cannot be lost.

Two complaints from the owner, 22 November 2026. The top bar could be
hidden by Qt's own right-click menu — whose one entry is the toolbar's
name, "CloneOne" — and once hidden there was nothing left to right-click
to bring it back. And a group opened a menu whose entries opened further
menus, sideways and then sideways again, to reach one long tool name.
"""

from __future__ import annotations

import sys

import pytest
from PySide6.QtCore import Qt
from PySide6.QtGui import QKeyEvent

from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.theme import COLOURS
from cloneone.desktop.tool_catalog import CLONING_METHODS, PROTEIN_ANALYSIS
from cloneone.desktop.tool_menu import ToolMenu


@pytest.fixture
def window(qtbot, library):
    library.create_project("GFP expression in E. coli")
    w = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(w)
    return w


@pytest.fixture
def panel(qtbot):
    widget = ToolMenu(PROTEIN_ANALYSIS)
    qtbot.addWidget(widget)
    return widget


# -- the top bar stays ------------------------------------------------------


def test_the_window_offers_no_menu_that_hides_the_toolbar(window):
    """Qt's own popup held one entry, "CloneOne", that hid the bar for good."""

    assert window.createPopupMenu() is None


def test_the_toolbar_cannot_be_put_away(window):
    assert not window.toolbar.toggleViewAction().isEnabled()
    assert not window.toolbar.toggleViewAction().isVisible()
    assert not window.toolbar.isMovable()
    # A right-click on the bar itself does nothing at all.
    assert window.toolbar.contextMenuPolicy() == Qt.ContextMenuPolicy.PreventContextMenu


def test_the_toolbar_is_still_there_after_the_action_behind_it_is_fired(window):
    """Even driven directly, the action that used to hide it does not."""

    window.toolbar.toggleViewAction().trigger()
    assert not window.toolbar.isHidden()


# -- the panel --------------------------------------------------------------


def test_the_whole_group_is_visible_when_it_opens(panel):
    """Nothing opens sideways, and nothing is hidden behind a hover."""

    rows = panel.rows()
    assert [row.label for row in rows] == [
        "Sequence analysis",
        "Protein Sequence Analysis",
        "Expression analysis",
        "Prokaryotic",
        "Prokaryotic Expression Analysis",
        "Eukaryotic",
        "Protein Targeting & Secretion Analysis",
    ]
    assert all(row.visible for row in rows)


def test_each_level_is_indented_under_the_one_above(panel):
    depths = {row.label: row.depth for row in panel.rows()}
    assert depths["Expression analysis"] == 0
    assert depths["Prokaryotic"] == 1
    assert depths["Prokaryotic Expression Analysis"] == 2


def test_a_heading_collapses_in_place_and_takes_its_branch_with_it(panel):
    panel.activate("Expression analysis")
    hidden = {row.label for row in panel.rows() if not row.visible}
    assert hidden == {
        "Prokaryotic",
        "Prokaryotic Expression Analysis",
        "Eukaryotic",
        "Protein Targeting & Secretion Analysis",
    }
    # The other branch is untouched: one heading folds, not the panel.
    shown = {row.label for row in panel.rows() if row.visible}
    assert {"Sequence analysis", "Protein Sequence Analysis"} <= shown
    panel.activate("Expression analysis")
    assert all(row.visible for row in panel.rows())


def test_collapsing_an_inner_heading_leaves_its_parent_open(panel):
    panel.activate("Prokaryotic")
    rows = {row.label: row for row in panel.rows()}
    assert not rows["Prokaryotic Expression Analysis"].visible
    assert rows["Prokaryotic"].visible
    assert rows["Eukaryotic"].visible
    assert rows["Protein Targeting & Secretion Analysis"].visible


def test_an_open_heading_is_marked_as_open(panel):
    rows = {row.label: row for row in panel.rows()}
    assert rows["Expression analysis"].expanded
    assert rows["Expression analysis"].is_heading
    assert not rows["Protein Sequence Analysis"].is_heading
    panel.activate("Expression analysis")
    assert not panel.rows()[2].expanded


def test_the_accent_marks_the_row_under_the_pointer_not_every_open_heading(panel):
    """The panel opens fully open, so colouring open headings says nothing.

    Every heading would be accented at once. The accent is kept for the
    one row being pointed at; a heading reads as a heading by its weight.
    """

    heading = panel._find("Expression analysis")
    assert heading.expanded
    assert COLOURS["ink"] in heading.caption.styleSheet()
    assert "700" in heading.caption.styleSheet()  # a heading is bold
    leaf = panel._find("Protein Sequence Analysis")
    assert "400" in leaf.caption.styleSheet()
    panel._set_current(heading)
    assert COLOURS["teal"] in heading.caption.styleSheet()
    assert COLOURS["ink"] in leaf.caption.styleSheet()


def test_a_heading_is_bold_and_a_tool_is_not(panel):
    heading = panel._find("Expression analysis")
    tool = panel._find("Protein Sequence Analysis")
    assert heading.caption.font().bold()
    assert not tool.caption.font().bold()
    assert "700" in heading.caption.styleSheet()
    assert "400" in tool.caption.styleSheet()


def test_the_panel_is_narrow_and_a_long_name_is_cut_rather_than_widening_it(panel, qtbot):
    """One long tool name used to set the width of the whole list."""

    from cloneone.desktop.tool_menu import MAX_WIDTH

    panel.show()
    qtbot.waitExposed(panel)
    assert panel.width() <= MAX_WIDTH
    long_name = panel._find("Protein Targeting & Secretion Analysis")
    assert long_name.is_elided
    assert long_name.caption.text().endswith("…")
    # The name is still there in full for anyone who needs it.
    assert long_name.toolTip() == "Protein Targeting & Secretion Analysis"
    # A name that fits is left alone. Measured with the Mac's system font: the
    # offscreen display on a Windows test machine may have no Segoe UI.
    short = panel._find("Prokaryotic")
    if sys.platform == "darwin":
        assert not short.is_elided
        assert short.caption.text() == "Prokaryotic"


def test_no_group_panel_is_wider_than_the_cap(window):
    from cloneone.desktop.tool_catalog import TOOL_SECTIONS
    from cloneone.desktop.tool_menu import MAX_WIDTH, MIN_WIDTH

    for section in TOOL_SECTIONS:
        for group in section.groups:
            panel = window.group_menu(group.key)
            if panel is None:
                continue
            assert MIN_WIDTH <= panel.width() <= MAX_WIDTH, group.key


def test_a_tool_is_one_click_and_the_panel_closes(panel, qtbot):
    panel.show()
    with qtbot.waitSignal(panel.toolChosen) as blocker:
        panel.activate("Protein Targeting & Secretion Analysis")
    entry, method = blocker.args
    assert entry.route == "protein-targeting"
    assert method == ""
    assert not panel.isVisible()


def test_a_real_click_on_a_row_lands_on_that_row(panel, qtbot):
    """The rows do not take the press themselves, so the panel must.

    activate() is what the other tests drive; this one goes through the
    mouse, which is the path that actually has to work.
    """

    from PySide6.QtCore import QPoint

    panel.show()
    qtbot.waitExposed(panel)
    row = panel._find("Protein Sequence Analysis")
    with qtbot.waitSignal(panel.toolChosen) as blocker:
        qtbot.mouseClick(
            panel,
            Qt.MouseButton.LeftButton,
            pos=row.geometry().center() + QPoint(0, panel.scroller.y()),
        )
    assert blocker.args[0].route == "protein-analysis"


def test_a_real_click_on_a_heading_folds_it(panel, qtbot):
    from PySide6.QtCore import QPoint

    panel.show()
    qtbot.waitExposed(panel)
    row = panel._find("Expression analysis")
    qtbot.mouseClick(
        panel,
        Qt.MouseButton.LeftButton,
        pos=row.geometry().center() + QPoint(0, panel.scroller.y()),
    )
    assert not panel._find("Prokaryotic").isVisible()


def test_a_heading_does_not_open_a_tool(panel, qtbot):
    with qtbot.assertNotEmitted(panel.toolChosen):
        panel.activate("Expression analysis")


def test_a_cloning_strategy_comes_back_with_the_tool(qtbot):
    from cloneone.desktop.tool_catalog import CLONING

    menu = ToolMenu(CLONING)
    qtbot.addWidget(menu)
    labels = [row.label for row in menu.rows()]
    for method in CLONING_METHODS:
        assert method in labels
    with qtbot.waitSignal(menu.toolChosen) as blocker:
        menu.activate("Golden Gate")
    entry, method = blocker.args
    assert method == "Golden Gate"
    assert entry.label == "CDS (protein)"


def test_the_keyboard_walks_the_rows_and_opens_one(panel, qtbot):
    def press(key):
        panel.keyPressEvent(QKeyEvent(QKeyEvent.Type.KeyPress, key, Qt.KeyboardModifier.NoModifier))

    press(Qt.Key.Key_Down)
    assert panel._current.label_text == "Sequence analysis"
    press(Qt.Key.Key_Down)
    assert panel._current.label_text == "Protein Sequence Analysis"
    with qtbot.waitSignal(panel.toolChosen) as blocker:
        press(Qt.Key.Key_Return)
    assert blocker.args[0].route == "protein-analysis"


def test_the_left_and_right_keys_fold_a_heading(panel):
    def press(key):
        panel.keyPressEvent(QKeyEvent(QKeyEvent.Type.KeyPress, key, Qt.KeyboardModifier.NoModifier))

    press(Qt.Key.Key_Down)  # onto "Sequence analysis"
    press(Qt.Key.Key_Left)
    assert not panel.rows()[1].visible
    press(Qt.Key.Key_Right)
    assert panel.rows()[1].visible


def test_a_collapsed_row_is_skipped_by_the_arrows(panel):
    def press(key):
        panel.keyPressEvent(QKeyEvent(QKeyEvent.Type.KeyPress, key, Qt.KeyboardModifier.NoModifier))

    panel.activate("Sequence analysis")  # folds "Protein Sequence Analysis" away
    press(Qt.Key.Key_Down)
    press(Qt.Key.Key_Down)
    assert panel._current.label_text == "Expression analysis"


# -- the panel on the window ------------------------------------------------


def test_a_group_button_opens_its_panel_under_itself(window, qtbot):
    window.show()
    qtbot.waitExposed(window)
    window.toolbar_actions["protein_analysis"].trigger()
    panel = window.group_menu("protein_analysis")
    assert panel.isVisible()
    button = window.toolbar.widgetForAction(window.toolbar_actions["protein_analysis"])
    assert panel.y() >= button.mapToGlobal(button.rect().bottomLeft()).y() - 1
    panel.close()


def test_choosing_a_tool_in_a_panel_asks_the_window_for_it(window, qtbot):
    panel = window.group_menu("protein_analysis")
    with qtbot.waitSignal(window.toolRequested) as blocker:
        panel.activate("Protein Sequence Analysis")
    assert blocker.args[0].route == "protein-analysis"


def test_every_group_of_several_tools_has_a_panel(window):
    from cloneone.desktop.tool_catalog import TOOL_SECTIONS

    for section in TOOL_SECTIONS:
        for group in section.groups:
            single = len(group.entries) == 1 and not group.entries[0].is_menu
            panel = window.group_menu(group.key)
            assert (panel is None) == single, group.key
            if panel is not None:
                assert panel.tool_labels(), group.key
