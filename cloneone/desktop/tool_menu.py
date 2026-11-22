"""One toolbar group's tools, as a list that expands where it stands.

A group used to open a menu whose entries opened further menus, sideways
and then sideways again: "Protein Analysis ▸ Expression analysis ▸
Prokaryotic ▸ Prokaryotic Expression Analysis". Four targets to hit, each
one moving, the last of them a long name in a strip of its own.

This panel puts the same tree in one place. The group's name is at the
top, and under it every heading and every tool in the order the catalogue
holds them, each level indented from the one above. A heading expands and
collapses in place — the list grows downwards, nothing opens to the side,
and nothing moves out from under the pointer. A tool opens on a single
click.

Nothing is hidden at the start: the largest group is ten rows, so the
whole group is visible when it opens, and collapsing is there to put a
branch away rather than to go looking for one.
"""

from __future__ import annotations

from dataclasses import dataclass

from PySide6.QtCore import QEvent, QPoint, Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QFrame,
    QHBoxLayout,
    QLabel,
    QScrollArea,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.icons import icon
from cloneone.desktop.theme import COLOURS

ROW_HEIGHT = 34
# At this width every pixel spent on furniture is a pixel taken off the
# names, so the step between levels and the margins are kept tight. The
# bold heading against the plain tool carries the hierarchy as much as
# the indent does.
INDENT = 12
LEFT_PADDING = 10
MIN_WIDTH = 158
# A narrow panel, the same width wherever it can be: a long tool name is
# cut with an ellipsis rather than widening the whole list for one row.
MAX_WIDTH = 192
# What a row needs beside its text: the chevron, its gap, the right margin.
CHEVRON = 16
TRAILING = CHEVRON + 4 + 8
# Beyond this the panel scrolls rather than growing past the window.
MAX_VISIBLE_ROWS = 14


@dataclass(frozen=True)
class MenuRow:
    """One line of the panel, as something that can be read in a test."""

    label: str
    depth: int
    is_heading: bool
    expanded: bool
    visible: bool


class _Row(QWidget):
    """A heading that opens, or a tool that runs."""

    def __init__(self, label: str, depth: int, *, heading: bool, parent=None):
        super().__init__(parent)
        self.label_text = label
        self.depth = depth
        self.is_heading = heading
        self.expanded = True
        self.parent_row: _Row | None = None
        self.child_rows: list[_Row] = []
        self._hovered = False
        self.setFixedHeight(ROW_HEIGHT)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setAttribute(Qt.WidgetAttribute.WA_Hover, True)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)

        row = QHBoxLayout(self)
        row.setContentsMargins(LEFT_PADDING + depth * INDENT, 0, 8, 0)
        row.setSpacing(4)
        self.caption = QLabel(label)
        self.caption.setTextInteractionFlags(Qt.TextInteractionFlag.NoTextInteraction)
        font = QFont()
        font.setPointSize(13)
        font.setBold(heading)
        self.caption.setFont(font)
        # The label must be allowed to be narrower than its text, or it
        # would hold the panel open at the width of the longest name.
        self.caption.setMinimumWidth(0)
        self.caption.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.setToolTip(label)
        row.addWidget(self.caption, 1)
        self.chevron = QLabel()
        self.chevron.setFixedSize(CHEVRON, CHEVRON)
        row.addWidget(self.chevron, 0, Qt.AlignmentFlag.AlignVCenter)
        self.chevron.setVisible(heading)
        self._paint()

    # -- appearance --------------------------------------------------------

    def _paint(self) -> None:
        """A heading reads as a heading by its weight, not by its colour.

        The panel opens with every heading already open, so colouring an
        open one would colour nearly all of them and say nothing. The
        accent is kept for the row under the pointer, which is the one
        thing worth pointing out.
        """

        colour = COLOURS["teal"] if self._hovered else COLOURS["ink"]
        weight = "700" if self.is_heading else "400"
        background = COLOURS["line_soft"] if self._hovered else "transparent"
        self.setStyleSheet(f"background: {background};")
        self.caption.setStyleSheet(f"color: {colour}; font-weight: {weight}; background: none;")
        if self.is_heading:
            name = "expand_less" if self.expanded else "expand_more"
            tint = COLOURS["teal"] if self._hovered else COLOURS["muted"]
            self.chevron.setPixmap(icon(name, tint, CHEVRON).pixmap(CHEVRON, CHEVRON))

    def text_width(self) -> int:
        """What is left for the name once the row's furniture is paid for."""

        return max(0, self.width() - (LEFT_PADDING + self.depth * INDENT) - TRAILING)

    def apply_elide(self) -> None:
        """Cut a name that will not fit, and keep the whole of it on hover."""

        room = self.text_width()
        metrics = self.caption.fontMetrics()
        if room <= 0:  # pragma: no cover - the row always has some width
            return
        self.caption.setText(metrics.elidedText(self.label_text, Qt.TextElideMode.ElideRight, room))

    @property
    def is_elided(self) -> bool:
        return self.caption.text() != self.label_text

    def resizeEvent(self, event) -> None:  # Qt's own name
        self.apply_elide()
        super().resizeEvent(event)

    def set_expanded(self, expanded: bool) -> None:
        if not self.is_heading:
            return
        self.expanded = bool(expanded)
        self._paint()

    def enterEvent(self, event) -> None:
        self._hovered = True
        self._paint()
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:
        self._hovered = False
        self._paint()
        super().leaveEvent(event)


class ToolMenu(QFrame):
    """The panel a toolbar group opens.

    ``toolChosen`` carries the entry and, for a cloning tool, the strategy
    it is to open on; the panel closes itself as it emits.
    """

    toolChosen = Signal(object, str)

    def __init__(self, group, parent=None):
        super().__init__(parent, Qt.WindowType.Popup)
        self.group = group
        self.setObjectName("toolMenu")
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground, False)
        self.setStyleSheet(
            f"QFrame#toolMenu {{ background: {COLOURS['window']};"
            f" border: 1px solid {COLOURS['ring']}; border-radius: 8px; }}"
        )
        self.rows_in_order: list[_Row] = []
        self._entries: dict[int, object] = {}
        self._methods: dict[int, str] = {}
        # Which row the arrow keys are on; nothing, until a key is pressed.
        self._current: _Row | None = None

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        heading = QLabel(group.label)
        heading_font = QFont()
        heading_font.setPointSize(11)
        heading_font.setBold(True)
        heading.setFont(heading_font)
        heading.setStyleSheet(
            f"color: {COLOURS['muted']}; padding: 9px {LEFT_PADDING}px 7px {LEFT_PADDING}px;"
            f" border-bottom: 1px solid {COLOURS['line_soft']};"
        )
        outer.addWidget(heading)

        self.body = QWidget()
        self.body.setStyleSheet(f"background: {COLOURS['window']};")
        self.column = QVBoxLayout(self.body)
        self.column.setContentsMargins(0, 6, 0, 8)
        self.column.setSpacing(0)
        self._add_entries(group.entries, depth=0, parent_row=None)
        self.column.addStretch(1)

        self.scroller = QScrollArea()
        self.scroller.setWidget(self.body)
        self.scroller.setWidgetResizable(True)
        self.scroller.setFrameShape(QFrame.Shape.NoFrame)
        self.scroller.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroller.setStyleSheet(
            f"QScrollArea {{ background: {COLOURS['window']}; }}"
            f" QScrollArea > QWidget > QWidget {{ background: {COLOURS['window']}; }}"
        )
        outer.addWidget(self.scroller)
        self.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self._resize_to_rows()

    # -- building ----------------------------------------------------------

    def _add_entries(self, entries, *, depth: int, parent_row: _Row | None) -> None:
        for entry in entries:
            heading = bool(entry.children or entry.methods)
            row = _Row(entry.label, depth, heading=heading, parent=self.body)
            row.parent_row = parent_row
            if parent_row is not None:
                parent_row.child_rows.append(row)
            self.column.addWidget(row)
            self.rows_in_order.append(row)
            if not heading:
                self._entries[id(row)] = entry
                continue
            if entry.children:
                self._add_entries(entry.children, depth=depth + 1, parent_row=row)
                continue
            # A cloning tool is opened on a strategy, never without one, so
            # the strategies are what this heading opens into.
            for method in entry.methods:
                leaf = _Row(method, depth + 1, heading=False, parent=self.body)
                leaf.parent_row = row
                row.child_rows.append(leaf)
                self.column.addWidget(leaf)
                self.rows_in_order.append(leaf)
                self._entries[id(leaf)] = entry
                self._methods[id(leaf)] = method

    def _resize_to_rows(self) -> None:
        shown = [row for row in self.rows_in_order if self._is_visible(row)]
        widest = max(
            (
                row.caption.fontMetrics().horizontalAdvance(row.label_text)
                + LEFT_PADDING
                + row.depth * INDENT
                + TRAILING
                for row in self.rows_in_order
            ),
            default=MIN_WIDTH,
        )
        width = max(MIN_WIDTH, min(MAX_WIDTH, widest))
        rows = min(len(shown), MAX_VISIBLE_ROWS)
        height = self.layout().itemAt(0).widget().sizeHint().height() + rows * ROW_HEIGHT + 16
        self.setFixedSize(width, height)

    @staticmethod
    def _is_visible(row: _Row) -> bool:
        parent = row.parent_row
        while parent is not None:
            if not parent.expanded:
                return False
            parent = parent.parent_row
        return True

    def _apply_visibility(self) -> None:
        for row in self.rows_in_order:
            row.setVisible(self._is_visible(row))
        self._resize_to_rows()

    # -- what a test reads -------------------------------------------------

    def rows(self) -> list[MenuRow]:
        """Every line of the panel, in the order it is drawn."""

        return [
            MenuRow(
                label=row.label_text,
                depth=row.depth,
                is_heading=row.is_heading,
                expanded=row.expanded,
                visible=self._is_visible(row),
            )
            for row in self.rows_in_order
        ]

    def tool_labels(self) -> list[str]:
        """The tools this panel can open, each named once.

        A cloning tool is reached through its strategies, so its four rows
        are four ways into one tool and it is named once, by its own name
        rather than by a strategy's.
        """

        found: list[str] = []
        for row in self.rows_in_order:
            entry = self._entries.get(id(row))
            if entry is not None and entry.label not in found:
                found.append(entry.label)
        return found

    def _find(self, label: str) -> _Row:
        for row in self.rows_in_order:
            if row.label_text == label:
                return row
        raise KeyError(f"{label!r} is not in the {self.group.label} panel")

    def activate(self, label: str) -> None:
        """Click the row with this label: open the tool, or fold the heading."""

        self._activate(self._find(label))

    def set_expanded(self, label: str, expanded: bool) -> None:
        self._find(label).set_expanded(expanded)
        self._apply_visibility()

    # -- acting ------------------------------------------------------------

    def _activate(self, row: _Row) -> None:
        if row.is_heading:
            row.set_expanded(not row.expanded)
            self._apply_visibility()
            return
        entry = self._entries.get(id(row))
        if entry is None:  # pragma: no cover - every leaf is registered
            return
        self.close()
        self.toolChosen.emit(entry, self._methods.get(id(row), ""))

    def mouseReleaseEvent(self, event) -> None:
        """A click anywhere on a row acts on that row.

        The rows do not take the press themselves: a popup that closes on
        the next click outside it would swallow the first press. Finding
        the row under the pointer here keeps one target per line, which is
        what the heading and the tool each need.
        """

        child = self.childAt(event.position().toPoint())
        while child is not None and not isinstance(child, _Row):
            child = child.parentWidget()
        if isinstance(child, _Row) and child.isVisible():
            self._activate(child)
            return
        super().mouseReleaseEvent(event)

    def keyPressEvent(self, event) -> None:
        key = event.key()
        if key in (Qt.Key.Key_Escape,):
            self.close()
            return
        shown = [row for row in self.rows_in_order if self._is_visible(row)]
        if not shown:  # pragma: no cover - a group always has a row
            super().keyPressEvent(event)
            return
        if key in (Qt.Key.Key_Down, Qt.Key.Key_Up):
            step = 1 if key == Qt.Key.Key_Down else -1
            here = shown.index(self._current) if self._current in shown else -step
            self._set_current(shown[(here + step) % len(shown)])
            return
        if key in (Qt.Key.Key_Return, Qt.Key.Key_Enter, Qt.Key.Key_Space):
            if self._current is not None:
                self._activate(self._current)
            return
        if key == Qt.Key.Key_Right and self._current is not None and self._current.is_heading:
            self._current.set_expanded(True)
            self._apply_visibility()
            return
        if key == Qt.Key.Key_Left and self._current is not None and self._current.is_heading:
            self._current.set_expanded(False)
            self._apply_visibility()
            return
        super().keyPressEvent(event)

    def _set_current(self, row: _Row) -> None:
        for other in self.rows_in_order:
            other._hovered = other is row
            other._paint()
        self._current = row

    # -- showing -----------------------------------------------------------

    def open_under(self, button: QWidget) -> None:
        """Open below the toolbar button, kept inside the screen."""

        self._current = None
        for row in self.rows_in_order:
            row._hovered = False
            row._paint()
        self._apply_visibility()
        corner = button.mapToGlobal(QPoint(0, button.height()))
        screen = button.screen()
        if screen is not None:
            available = screen.availableGeometry()
            x = min(max(corner.x(), available.left() + 4), available.right() - self.width() - 4)
            y = min(corner.y(), available.bottom() - self.height() - 4)
            corner = QPoint(x, y)
        self.move(corner)
        self.show()
        self.setFocus(Qt.FocusReason.PopupFocusReason)

    def event(self, event) -> bool:
        # A popup takes the keyboard while it is up, so Esc and the arrows
        # reach keyPressEvent rather than the window behind it.
        if event.type() == QEvent.Type.Show:
            self.activateWindow()
        return super().event(event)
