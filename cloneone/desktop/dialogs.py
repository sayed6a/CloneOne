"""Sheets for new projects, folders and sequences, and for renaming.

Each sheet calls ``on_submit`` with its values when OK is pressed. If that
raises a readable error (an illegal name, a name already taken), the sheet
shows the message and stays open.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QVBoxLayout,
    QWidget,
)

_USER_ERRORS = (ValueError, FileExistsError, FileNotFoundError, PermissionError)


@dataclass(frozen=True)
class SheetValues:
    name: str
    folder: str = ""
    topology: str = "linear"
    text: str = ""


class FormSheet(QDialog):
    def __init__(
        self,
        parent: QWidget,
        title: str,
        ok_text: str,
        on_submit: Callable[[SheetValues], object],
    ):
        super().__init__(parent)
        self.setWindowTitle(title)
        # No Qt "Sheet" window flag: a sheet never becomes the key window on
        # macOS, so the keyboard never reaches its fields. It stays window-modal.
        self.setWindowModality(Qt.WindowModality.WindowModal)
        self.setMinimumWidth(460)
        self._on_submit = on_submit
        self.result_value = None
        self._cursor_placed = False
        heading = QLabel(title)
        heading.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.form = QFormLayout()
        self.error_label = QLabel("")
        self.error_label.setWordWrap(True)
        self.error_label.setStyleSheet("color: #B3261E;")
        self.error_label.hide()
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Cancel | QDialogButtonBox.StandardButton.Ok
        )
        buttons.button(QDialogButtonBox.StandardButton.Ok).setText(ok_text)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addWidget(heading)
        layout.addLayout(self.form)
        layout.addWidget(self.error_label)
        layout.addWidget(buttons)

    def showEvent(self, event) -> None:  # noqa: N802
        """Open with the cursor in the first field, ready to type.

        Without this the buttons come first in the tab order (they are built
        before the subclass adds its rows), so the sheet opens with a button
        focused and typing goes nowhere.
        """
        super().showEvent(event)
        if self._cursor_placed:
            return
        self._cursor_placed = True
        row = self.form.itemAt(0, QFormLayout.ItemRole.FieldRole)
        field = row.widget() if row is not None else None
        if field is not None:
            field.setFocus(Qt.FocusReason.OtherFocusReason)

    def values(self) -> SheetValues:
        raise NotImplementedError

    def accept(self) -> None:
        try:
            self.result_value = self._on_submit(self.values())
        except _USER_ERRORS as exc:
            self.error_label.setText(str(exc).strip("'\""))
            self.error_label.show()
            return
        super().accept()


def _folder_combo(folders: Sequence[tuple[str, str]], default: str | None) -> QComboBox:
    combo = QComboBox()
    for rel_path, label in folders:
        combo.addItem(label, rel_path)
    index = combo.findData(default) if default is not None else -1
    combo.setCurrentIndex(max(0, index))
    return combo


class NewProjectDialog(FormSheet):
    def __init__(self, parent: QWidget, on_submit: Callable[[SheetValues], object]):
        super().__init__(parent, "New project", "Create", on_submit)
        self.name_field = QLineEdit()
        self.name_field.setPlaceholderText("For example: GFP expression in E. coli")
        self.form.addRow("Name", self.name_field)

    def values(self) -> SheetValues:
        return SheetValues(name=self.name_field.text())


class NewFolderDialog(FormSheet):
    def __init__(
        self,
        parent: QWidget,
        folders: Sequence[tuple[str, str]],
        default: str | None,
        on_submit: Callable[[SheetValues], object],
    ):
        super().__init__(parent, "New folder", "Create", on_submit)
        self.name_field = QLineEdit()
        self.name_field.setPlaceholderText("For example: Vectors")
        self.folder_combo = _folder_combo(folders, default)
        self.form.addRow("Name", self.name_field)
        self.form.addRow("Inside", self.folder_combo)

    def values(self) -> SheetValues:
        return SheetValues(name=self.name_field.text(), folder=self.folder_combo.currentData())


class NewSequenceDialog(FormSheet):
    def __init__(
        self,
        parent: QWidget,
        folders: Sequence[tuple[str, str]],
        default: str | None,
        on_submit: Callable[[SheetValues], object],
    ):
        super().__init__(parent, "New sequence", "Save", on_submit)
        self.name_field = QLineEdit()
        self.folder_combo = _folder_combo(folders, default)
        self.topology_combo = QComboBox()
        self.topology_combo.addItems(["Linear", "Circular"])
        self.text_field = QPlainTextEdit()
        self.text_field.setPlaceholderText(
            "Paste a sequence or FASTA. DNA and RNA are saved as GenBank, protein as FASTA."
        )
        self.text_field.setMinimumHeight(160)
        self.form.addRow("Name", self.name_field)
        self.form.addRow("Save in", self.folder_combo)
        self.form.addRow("Topology (DNA)", self.topology_combo)
        self.form.addRow("Sequence", self.text_field)

    def values(self) -> SheetValues:
        return SheetValues(
            name=self.name_field.text(),
            folder=self.folder_combo.currentData(),
            topology=self.topology_combo.currentText().lower(),
            text=self.text_field.toPlainText(),
        )


class RenameDialog(FormSheet):
    def __init__(self, parent: QWidget, name: str, on_submit: Callable[[SheetValues], object]):
        super().__init__(parent, "Rename", "Rename", on_submit)
        self.name_field = QLineEdit(name)
        self.name_field.selectAll()
        self.form.addRow("Name", self.name_field)

    def values(self) -> SheetValues:
        return SheetValues(name=self.name_field.text())

