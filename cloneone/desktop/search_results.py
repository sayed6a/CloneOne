"""What a search found, shown under the search box.

Matches used to be added to the end of the repository tree, below the
Trash: the tree did not scroll to them, so a search could find something
and leave it out of sight. They belong where the typing is, so they drop
down from the search box and close again when the search is over.
"""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import QPoint, Qt, Signal
from PySide6.QtWidgets import (
    QFrame,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.library_store import folder_label
from cloneone.desktop.theme import COLOURS

ID_ROLE = Qt.ItemDataRole.UserRole + 31


class SearchResults(QFrame):
    """A list of matches that drops down from the search box."""

    chosen = Signal(str)  # item id
    # How many rows are listed. A search that matches half the library is a
    # search to narrow, not a list to scroll.
    MAX_ROWS = 12
    ROW_HEIGHT = 24

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.setObjectName("searchResults")
        self.setStyleSheet(
            f"QFrame#searchResults {{ background: {COLOURS['window']};"
            f" border: 1px solid {COLOURS['line']}; border-radius: 8px; }}"
        )
        self.list = QListWidget()
        self.list.setFrameShape(QFrame.Shape.NoFrame)
        self.list.setUniformItemSizes(True)
        self.list.itemClicked.connect(self._chose)
        self.note = QLabel("")
        self.note.setObjectName("muted")
        self.note.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(4)
        layout.addWidget(self.list)
        layout.addWidget(self.note)
        self.hide()

    # -- what is shown -----------------------------------------------------

    def show_for(self, records: Sequence[object], under: QWidget) -> None:
        """List these matches under that widget, or say there are none."""

        self.list.clear()
        shown = list(records)[: self.MAX_ROWS]
        for record in shown:
            folder = getattr(record, "rel_path", "")
            parent = folder.rsplit("/", 1)[0] if "/" in folder else ""
            entry = QListWidgetItem(f"{record.name} — {folder_label(parent)}")
            entry.setData(ID_ROLE, record.item_id)
            self.list.addItem(entry)
        total = len(records)
        self.list.setVisible(bool(shown))
        if shown:
            self.list.setCurrentRow(0)
            extra = total - len(shown)
            self.note.setText(f"{extra} more — keep typing to narrow it." if extra else "")
            self.note.setVisible(bool(extra))
        else:
            self.note.setText("Nothing in the library matches.")
            self.note.setVisible(True)
        self._place_under(under)
        self.show()
        self.raise_()

    def _place_under(self, under: QWidget) -> None:
        host = self.parentWidget()
        if host is None:
            return
        width = max(under.width(), 320)
        if under.isVisible():
            corner = under.mapTo(host, QPoint(0, under.height() + 4))
        else:
            # A narrow window folds the search box into the toolbar's
            # overflow, where it has no place on screen to hang from. The
            # list drops from the top right of the window instead, which is
            # where the box is when there is room for it.
            corner = QPoint(host.width() - width - 8, self._below_the_toolbar(host))

        rows = self.list.count()
        height = 12 + (rows * self.ROW_HEIGHT + 4 if rows else 0)
        if self.note.isVisible():
            height += self.note.sizeHint().height() + 4
        # Never off the bottom of the window.
        height = min(height, max(80, host.height() - corner.y() - 12))
        left = min(corner.x(), max(0, host.width() - width - 8))
        self.setGeometry(left, corner.y(), width, height)

    def is_open(self) -> bool:
        """Whether the list is dropped down.

        Not ``isVisible``: that is false whenever the window itself is not
        on screen, which is every widget before the window is shown.
        """

        return not self.isHidden()

    @staticmethod
    def _below_the_toolbar(host: QWidget) -> int:
        """The top of the window's content, under whatever bar is above it."""

        central = getattr(host, "centralWidget", lambda: None)()
        if central is None:
            return 56
        return central.mapTo(host, QPoint(0, 0)).y() + 4

    def rows(self) -> list[str]:
        return [self.list.item(row).text() for row in range(self.list.count())]

    def current_id(self) -> str | None:
        entry = self.list.currentItem()
        return str(entry.data(ID_ROLE)) if entry is not None else None

    # -- being driven from the search box ----------------------------------

    def step(self, delta: int) -> None:
        """Walk the list with the arrow keys while the typing stays in the box."""

        count = self.list.count()
        if not count:
            return
        self.list.setCurrentRow((self.list.currentRow() + delta) % count)

    def activate(self) -> bool:
        """Open the row that is selected; False when there is nothing to open."""

        item_id = self.current_id()
        if not item_id:
            return False
        self.hide()
        self.chosen.emit(item_id)
        return True

    def _chose(self, entry: QListWidgetItem) -> None:
        self.hide()
        self.chosen.emit(str(entry.data(ID_ROLE)))
