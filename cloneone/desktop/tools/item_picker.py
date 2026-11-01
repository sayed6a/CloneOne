"""Choosing a different library item for a tool, without leaving the screen."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS, TRACE_EXTENSIONS
from cloneone.desktop.library_store import LibraryStore, folder_label

ID_ROLE = Qt.ItemDataRole.UserRole + 21


def choosable_items(store: LibraryStore, extensions=SEQUENCE_EXTENSIONS) -> list[tuple[str, str]]:
    """Readable library items of these file types, as ``(item id, label)``."""
    allowed = {"." + str(extension).lstrip(".").lower() for extension in extensions}
    items = []
    for record in store.index.all_items():
        if record.status != "ok" or record.kind == "attachment":
            continue
        if "." + record.rel_path.rsplit(".", 1)[-1].lower() not in allowed:
            continue
        parent = record.rel_path.rsplit("/", 1)[0] if "/" in record.rel_path else ""
        items.append((record.item_id, f"{record.name} — {folder_label(parent)}"))
    return sorted(items, key=lambda pair: pair[1].casefold())


class ItemPickerDialog(QDialog):
    """A window-modal list of the library items a tool can work on."""

    def __init__(
        self,
        store: LibraryStore,
        *,
        extensions=SEQUENCE_EXTENSIONS,
        title: str = "Choose a sequence",
        parent: QWidget | None = None,
    ):
        super().__init__(parent)
        self.setWindowTitle(title)
        # Never a Qt sheet: a sheet window cannot be typed into on macOS.
        self.setWindowModality(Qt.WindowModality.WindowModal)
        self.setMinimumWidth(520)
        self.chosen_id: str | None = None

        heading = QLabel(title)
        heading.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.search_field = QLineEdit()
        self.search_field.setPlaceholderText("Search the library")
        self.search_field.setClearButtonEnabled(True)
        self.search_field.textChanged.connect(self._filter)
        self.list = QListWidget()
        self.list.itemDoubleClicked.connect(lambda _item: self.accept())
        self.empty_label = QLabel(
            "No matching files in your CloneOne library yet. Add them with Import."
        )
        self.empty_label.setObjectName("muted")
        self.empty_label.setWordWrap(True)
        self.empty_label.hide()
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Cancel | QDialogButtonBox.StandardButton.Open
        )
        buttons.button(QDialogButtonBox.StandardButton.Open).setText("Use this item")
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)

        layout = QVBoxLayout(self)
        layout.addWidget(heading)
        layout.addWidget(self.search_field)
        layout.addWidget(self.list, 1)
        layout.addWidget(self.empty_label)
        layout.addWidget(buttons)

        self._items = choosable_items(store, extensions)
        for item_id, label in self._items:
            entry = QListWidgetItem(label)
            entry.setData(ID_ROLE, item_id)
            self.list.addItem(entry)
        if not self._items:
            self.list.hide()
            self.empty_label.show()
            buttons.button(QDialogButtonBox.StandardButton.Open).setEnabled(False)
        else:
            self.list.setCurrentRow(0)

    def _filter(self, text: str) -> None:
        needle = str(text or "").strip().casefold()
        for row in range(self.list.count()):
            entry = self.list.item(row)
            entry.setHidden(bool(needle) and needle not in entry.text().casefold())

    def labels(self) -> list[str]:
        return [self.list.item(row).text() for row in range(self.list.count())]

    def visible_labels(self) -> list[str]:
        return [
            self.list.item(row).text()
            for row in range(self.list.count())
            if not self.list.item(row).isHidden()
        ]

    def accept(self) -> None:
        entry = self.list.currentItem()
        if entry is not None and not entry.isHidden():
            self.chosen_id = entry.data(ID_ROLE)
        super().accept()


TRACE_AND_SEQUENCE = SEQUENCE_EXTENSIONS + TRACE_EXTENSIONS
