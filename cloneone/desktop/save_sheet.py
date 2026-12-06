"""The Save sheet: where a tool's result is kept in the library (preview screen 3)."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop import host
from cloneone.desktop.library_store import LibraryStore
from cloneone.desktop.names import suggested_name
from cloneone.desktop_bridge import PendingResult, discard_pending

_FORMATS = (("GenBank (.gb)", None), ("FASTA (.fasta)", "fasta"))


def _display(path: Path) -> str:
    text, home = str(path), str(Path.home())
    return "~" + text[len(home) :] if text.startswith(home) else text


class SaveResultSheet(QDialog):
    saved = Signal(object)
    discarded = Signal()

    def __init__(
        self,
        store: LibraryStore,
        result: PendingResult,
        folders: Sequence[tuple[str, str]],
        default_folder: str | None,
        parent: QWidget | None = None,
    ):
        super().__init__(parent)
        self.store = store
        self.result = result
        self.record = None
        self.setWindowTitle("Save to library")
        # No Qt "Sheet" window flag: a sheet never becomes the key window on
        # macOS, so the keyboard never reaches its fields. It stays window-modal.
        self.setWindowModality(Qt.WindowModality.WindowModal)
        self.setMinimumWidth(560)
        suffix = Path(result.file_name).suffix
        self._is_genbank = suffix.lower() in LibraryStore.GENBANK_SUFFIXES

        heading = QLabel(f"Save the result from {result.tool_title}")
        heading.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.name_field = QLineEdit(suggested_name(Path(result.file_name).stem))
        self.folder_combo = QComboBox()
        for rel_path, label in folders:
            self.folder_combo.addItem(label, rel_path)
        index = self.folder_combo.findData(default_folder) if default_folder else -1
        self.folder_combo.setCurrentIndex(max(0, index))
        self.format_combo = QComboBox()
        for label, _value in _FORMATS:
            self.format_combo.addItem(label)
        input_names = [
            record.name
            for record in (store.index.get(item_id) for item_id in result.input_ids)
            if record is not None
        ]
        self.links_check = QCheckBox(
            f"Link to {', '.join(input_names)}, and record the step that made it"
        )
        self.links_check.setChecked(True)
        self.tags_field = QLineEdit()
        self.tags_field.setPlaceholderText("Separate tags with commas")
        self.notes_field = QPlainTextEdit()
        self.notes_field.setPlaceholderText("For example: colony numbers, glycerol stock box")
        self.notes_field.setFixedHeight(70)
        form = QFormLayout()
        form.addRow("Name", self.name_field)
        form.addRow("Save in", self.folder_combo)
        form.addRow("Save as", self.format_combo)
        form.addRow("", self.links_check)
        form.addRow("Tags", self.tags_field)
        form.addRow("Notes", self.notes_field)
        if not self._is_genbank:
            form.setRowVisible(self.format_combo, False)
        if not input_names:
            form.setRowVisible(self.links_check, False)

        self.destination_label = QLabel("")
        self.destination_label.setWordWrap(True)
        self.destination_label.setStyleSheet(
            f"font-family: {host.MONOSPACE_FONT}; font-size: 11px;"
        )
        self.error_label = QLabel("")
        self.error_label.setWordWrap(True)
        self.error_label.setStyleSheet("color: #B3261E;")
        self.error_label.hide()
        self.keep_both_button = QPushButton("Keep both")
        self.replace_button = QPushButton("Replace")
        self.keep_both_button.clicked.connect(lambda: self._save("keep_both"))
        self.replace_button.clicked.connect(lambda: self._save("replace"))
        self.keep_both_button.hide()
        self.replace_button.hide()
        self.later_button = QPushButton("Later")
        self.later_button.clicked.connect(self.reject)
        self.discard_button = QPushButton("Discard…")
        self.discard_button.clicked.connect(self._confirm_discard)
        self.save_button = QPushButton("Save")
        self.save_button.setObjectName("primary")
        self.save_button.setDefault(True)
        self.save_button.clicked.connect(lambda: self._save("ask"))
        buttons = QHBoxLayout()
        buttons.addWidget(self.discard_button)
        buttons.addStretch(1)
        buttons.addWidget(self.keep_both_button)
        buttons.addWidget(self.replace_button)
        buttons.addWidget(self.later_button)
        buttons.addWidget(self.save_button)

        layout = QVBoxLayout(self)
        layout.addWidget(heading)
        layout.addLayout(form)
        layout.addWidget(self.destination_label)
        layout.addWidget(self.error_label)
        layout.addLayout(buttons)
        for signal in (
            self.name_field.textChanged,
            self.folder_combo.currentIndexChanged,
            self.format_combo.currentIndexChanged,
        ):
            signal.connect(self._update_destination)
        self._update_destination()

    def _save_as(self) -> str | None:
        return _FORMATS[self.format_combo.currentIndex()][1] if self._is_genbank else None

    def _update_destination(self, *_args) -> None:
        suffix = ".fasta" if self._save_as() == "fasta" else Path(self.result.file_name).suffix
        folder = self.folder_combo.currentData() or ""
        path = self.store.root / folder / f"{self.name_field.text().strip()}{suffix}"
        self.destination_label.setText(_display(path))
        self.error_label.hide()
        self.keep_both_button.hide()
        self.replace_button.hide()
        has_folder = self.folder_combo.count() > 0
        self.save_button.setEnabled(has_folder)
        if not has_folder:
            self.destination_label.setText("")
            self.error_label.setText(
                "Create a project first with New project at the bottom of the sidebar. "
                "Until then this result waits under Unsaved results."
            )
            self.error_label.show()

    def _save(self, collision: str) -> None:
        try:
            self.record = self.store.save_pending_result(
                self.result,
                self.folder_combo.currentData(),
                self.name_field.text(),
                collision=collision,
                tags=[tag.strip() for tag in self.tags_field.text().split(",") if tag.strip()],
                notes=self.notes_field.toPlainText(),
                link_inputs=self.links_check.isChecked(),
                save_as=self._save_as(),
            )
        except FileExistsError as exc:
            self.error_label.setText(f"{exc} Keep both, or replace it (the old one goes to Trash)?")
            self.error_label.show()
            self.keep_both_button.show()
            self.replace_button.show()
            return
        except (ValueError, PermissionError, FileNotFoundError) as exc:
            self.error_label.setText(str(exc))
            self.error_label.show()
            return
        self.saved.emit(self.record)
        self.accept()

    def _confirm_discard(self) -> None:
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Warning)
        box.setText(f"Discard {self.result.file_name}?")
        box.setInformativeText("The result will be deleted. You can run the tool again later.")
        box.addButton(QMessageBox.StandardButton.Cancel)
        discard = box.addButton("Discard", QMessageBox.ButtonRole.DestructiveRole)
        box.setWindowModality(Qt.WindowModality.WindowModal)
        box.finished.connect(
            lambda _code: self.discard_pending_now() if box.clickedButton() is discard else None
        )
        box.open()

    def discard_pending_now(self) -> None:
        discard_pending(self.result)
        self.discarded.emit()
        self.reject()
