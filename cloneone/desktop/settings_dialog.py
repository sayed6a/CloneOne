"""CloneOne › Settings…: where the library lives."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.paths import DesktopSettings, is_icloud_synced


def _display(path: Path) -> str:
    text, home = str(path), str(Path.home())
    return "~" + text[len(home) :] if text.startswith(home) else text


class SettingsDialog(QDialog):
    def __init__(
        self, settings: DesktopSettings, *, home: Path | None = None, parent: QWidget | None = None
    ):
        super().__init__(parent)
        self.setWindowTitle("Settings")
        self.setWindowModality(Qt.WindowModality.WindowModal)
        self.setMinimumWidth(520)
        self._settings = settings
        self._home = home
        self._location = Path(settings.library_root)

        heading = QLabel("Library")
        heading.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.location_label = QLabel("")
        self.location_label.setStyleSheet("font-family: Menlo; font-size: 12px;")
        self.location_label.setWordWrap(True)
        self.change_button = QPushButton("Change…")
        self.change_button.clicked.connect(self._choose)
        row = QHBoxLayout()
        row.addWidget(self.location_label, 1)
        row.addWidget(self.change_button)
        hint = QLabel(
            "Good places: Documents, an external drive, or a lab shared drive. "
            "Changing the location opens or creates a library there; the current one stays "
            "where it is."
        )
        hint.setWordWrap(True)
        hint.setObjectName("muted")
        self.icloud_warning = QLabel(
            "This folder is synced by iCloud Drive. iCloud can move files off this Mac and "
            "damage the library index. A folder that is not synced is safer."
        )
        self.icloud_warning.setWordWrap(True)
        self.icloud_warning.setStyleSheet(
            "color: #5C4300; background: #FFF4D6; padding: 6px 8px; border-radius: 6px;"
        )
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Cancel | QDialogButtonBox.StandardButton.Ok
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addWidget(heading)
        layout.addLayout(row)
        layout.addWidget(hint)
        layout.addWidget(self.icloud_warning)
        layout.addWidget(buttons)
        self.set_location(self._location)

    def set_location(self, path: Path) -> None:
        self._location = Path(path)
        self.location_label.setText(_display(self._location))
        self.icloud_warning.setVisible(is_icloud_synced(self._location, home=self._home))

    def _choose(self) -> None:
        chosen = QFileDialog.getExistingDirectory(
            self, "Choose a folder for the CloneOne library", str(self._location.parent)
        )
        if chosen:
            self.set_location(Path(chosen))

    def settings(self) -> DesktopSettings:
        return replace(self._settings, library_root=self._location)
