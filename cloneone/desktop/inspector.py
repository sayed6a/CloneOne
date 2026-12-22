"""The inspector on the right: properties, where the file is saved, links, tags and notes."""

from __future__ import annotations

import shutil
import subprocess
from datetime import datetime
from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop import host
from cloneone.desktop.item_list import day_month_year, length_text, modified_text
from cloneone.desktop.library_store import LibraryStore, folder_label


def _heading(text: str) -> QLabel:
    label = QLabel(text.upper())
    label.setStyleSheet("font-size: 11px; font-weight: 700; color: #5F6570; margin-top: 12px;")
    return label


def _value(text: str = "") -> QLabel:
    label = QLabel(text)
    label.setWordWrap(True)
    label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    return label


def _display_path(path: Path) -> str:
    text = str(path)
    home = str(Path.home())
    return "~" + text[len(home) :] if text.startswith(home) else text


class Inspector(QWidget):
    """Shows the selected item, or the selected folder when no item is selected."""

    itemLinkActivated = Signal(str)

    def __init__(self, store: LibraryStore, parent: QWidget | None = None):
        super().__init__(parent)
        self.store = store
        self._item_id: str | None = None
        self._folder_path: Path | None = None

        # Item page
        self.name_value, self.type_value, self.length_value = _value(), _value(), _value()
        self.folder_value, self.made_value = _value(), _value()
        self.created_value, self.modified_value = _value(), _value()
        properties = QFormLayout()
        for label, widget in (
            ("Name", self.name_value),
            ("Type", self.type_value),
            ("Length", self.length_value),
            ("Folder", self.folder_value),
            ("Made by", self.made_value),
            ("Created", self.created_value),
            ("Modified", self.modified_value),
        ):
            properties.addRow(label, widget)
        self.path_label = _value()
        self.path_label.setStyleSheet(
            f"font-family: {host.MONOSPACE_FONT}; font-size: 11px; background: white; border: 1px solid #DADDE1;"
            " border-radius: 6px; padding: 6px 8px;"
        )
        self.finder_button = QPushButton(host.SHOW_IN_FILE_MANAGER)
        self.finder_button.clicked.connect(self.show_in_finder)
        self.export_button = QPushButton("Export…")
        self.export_button.clicked.connect(self.export_copy)
        file_buttons = QHBoxLayout()
        file_buttons.addWidget(self.finder_button)
        file_buttons.addWidget(self.export_button)
        file_buttons.addStretch(1)
        self.links_box = QVBoxLayout()
        self.no_links_label = QLabel("No linked items yet.")
        self.no_links_label.setObjectName("muted")
        self.links_box.addWidget(self.no_links_label)
        self.tags_field = QLineEdit()
        self.tags_field.setPlaceholderText("Separate tags with commas")
        self.tags_field.editingFinished.connect(self.save_tags)
        self.notes_field = QPlainTextEdit()
        self.notes_field.setPlaceholderText("Notes about this item")
        self.notes_field.setFixedHeight(110)
        self.notes_field.textChanged.connect(self._notes_changed)
        item_page = QWidget()
        item_layout = QVBoxLayout(item_page)
        item_layout.setContentsMargins(16, 8, 16, 16)
        item_layout.addWidget(_heading("Properties"))
        item_layout.addLayout(properties)
        item_layout.addWidget(_heading("Saved as"))
        item_layout.addWidget(self.path_label)
        item_layout.addLayout(file_buttons)
        item_layout.addWidget(_heading("Linked items"))
        item_layout.addLayout(self.links_box)
        item_layout.addWidget(_heading("Tags"))
        item_layout.addWidget(self.tags_field)
        item_layout.addWidget(_heading("Notes"))
        item_layout.addWidget(self.notes_field)
        item_layout.addStretch(1)

        # Folder page
        self.folder_title = QLabel("")
        self.folder_title.setStyleSheet("font-weight: 700; font-size: 13px;")
        self.folder_path_label = _value()
        self.folder_path_label.setStyleSheet(self.path_label.styleSheet())
        self.folder_finder_button = QPushButton(host.SHOW_IN_FILE_MANAGER)
        self.folder_finder_button.clicked.connect(self.show_in_finder)
        folder_page = QWidget()
        folder_layout = QVBoxLayout(folder_page)
        folder_layout.setContentsMargins(16, 8, 16, 16)
        folder_layout.addWidget(_heading("Folder"))
        folder_layout.addWidget(self.folder_title)
        folder_layout.addWidget(self.folder_path_label)
        folder_layout.addWidget(self.folder_finder_button, 0, Qt.AlignmentFlag.AlignLeft)
        folder_layout.addStretch(1)

        self.pages = QStackedWidget()
        self.pages.addWidget(item_page)
        self.pages.addWidget(folder_page)
        self._item_page, self._folder_page = item_page, folder_page
        scroll = QScrollArea()
        scroll.setWidget(self.pages)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(scroll)
        self.setStyleSheet("Inspector { background: #FAFAFB; }")
        if store.read_only:
            for widget in (self.tags_field, self.notes_field):
                widget.setReadOnly(True)

    # -- showing -----------------------------------------------------------

    def show_item(self, item_id: str) -> None:
        record = self.store.index.get(item_id)
        if record is None:
            return
        self.save_notes()
        self._item_id = item_id
        self._folder_path = None
        self.name_value.setText(record.name)
        self.type_value.setText(record.type_label)
        self.length_value.setText(length_text(record) or "—")
        parent = record.rel_path.rsplit("/", 1)[0] if "/" in record.rel_path else ""
        self.folder_value.setText("Trash" if record.status == "trashed" else folder_label(parent))
        self.made_value.setText(record.created_by or "—")
        self.created_value.setText(_format_time(record.created_at))
        self.modified_value.setText(modified_text(record))
        self.path_label.setText(_display_path(self.store.item_path(record.rel_path)))
        self._fill_links(item_id)
        self.tags_field.setText(", ".join(record.tags))
        self.notes_field.blockSignals(True)
        self.notes_field.setPlainText(record.notes)
        self.notes_field.blockSignals(False)
        self._notes_dirty = False
        self.pages.setCurrentWidget(self._item_page)

    def show_folder(self, title: str, path: Path) -> None:
        self.save_notes()
        self._item_id = None
        self._folder_path = path
        self.folder_title.setText(title)
        self.folder_path_label.setText(_display_path(path))
        self.folder_finder_button.setVisible(path.exists())
        self.pages.setCurrentWidget(self._folder_page)

    def link_buttons(self) -> list[QPushButton]:
        return [
            self.links_box.itemAt(i).widget().findChild(QPushButton)
            for i in range(self.links_box.count())
            if self.links_box.itemAt(i).widget() is not None
            and self.links_box.itemAt(i).widget().findChild(QPushButton) is not None
        ]

    def _fill_links(self, item_id: str) -> None:
        while self.links_box.count() > 1:
            widget = self.links_box.takeAt(1).widget()
            if widget is not None:
                widget.deleteLater()
        links = self.store.index.links_for(item_id)
        self.no_links_label.setVisible(not links)
        for link in links:
            other_id = link.to_id if link.from_id == item_id else link.from_id
            other = self.store.index.get(other_id)
            if other is None:
                continue
            relation = link.relation.capitalize() if link.from_id == item_id else "Used to make"
            row = QWidget()
            row_layout = QHBoxLayout(row)
            row_layout.setContentsMargins(0, 0, 0, 0)
            label = QLabel(relation)
            label.setObjectName("muted")
            label.setFixedWidth(96)
            button = QPushButton(other.name)
            button.setFlat(True)
            button.setStyleSheet("color: #145DA0; font-weight: 600; text-align: left; border: 0;")
            button.clicked.connect(
                lambda _checked=False, i=other_id: self.itemLinkActivated.emit(i)
            )
            row_layout.addWidget(label)
            row_layout.addWidget(button, 1)
            self.links_box.addWidget(row)

    # -- editing -----------------------------------------------------------

    def save_tags(self) -> None:
        if self._item_id and not self.store.read_only:
            tags = [tag.strip() for tag in self.tags_field.text().split(",")]
            self.store.index.set_tags(self._item_id, tags)

    def _notes_changed(self) -> None:
        self._notes_dirty = True

    def save_notes(self) -> None:
        if self._item_id and getattr(self, "_notes_dirty", False) and not self.store.read_only:
            self.store.index.set_notes(self._item_id, self.notes_field.toPlainText())
        self._notes_dirty = False

    def focusOutEvent(self, event) -> None:  # noqa: N802
        self.save_notes()
        super().focusOutEvent(event)

    # -- files -------------------------------------------------------------

    def _current_path(self) -> Path | None:
        if self._item_id:
            return self.store.path_of(self._item_id)
        return self._folder_path

    def show_in_finder(self) -> None:
        path = self._current_path()
        if path is not None:
            host.reveal(path, run=subprocess.run)

    def export_copy(self) -> None:
        path = self._current_path()
        if path is None or not path.is_file():
            return
        target, _ = QFileDialog.getSaveFileName(
            self, "Export a copy", str(Path.home() / "Desktop" / path.name)
        )
        if target:
            shutil.copy2(path, target)


def _format_time(value: str) -> str:
    try:
        return day_month_year(datetime.fromisoformat(value).astimezone(), with_time=True)
    except (TypeError, ValueError):
        return value or "—"
