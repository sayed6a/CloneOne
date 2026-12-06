"""The trial in the window: the countdown in the status bar and the key dialog."""

from __future__ import annotations

import sys
from pathlib import Path

from PySide6.QtCore import QEvent, QObject, Qt
from PySide6.QtWidgets import (
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QToolButton,
    QVBoxLayout,
)

from cloneone.desktop import host
from cloneone.desktop.library_index import index_path
from cloneone.desktop.paths import support_dir
from cloneone.desktop.theme import COLOURS
from cloneone.licensing.keys import KEY_FILE_SUFFIX, KeyRejected, load_codes, load_public_key
from cloneone.licensing.records import (
    DefaultsStore,
    JsonFileStore,
    KeychainStore,
    RecordBook,
)
from cloneone.licensing.trial import State, Trial, TrialStatus

KEYCHAIN_SERVICE = "org.cloneone.desktop.trial"
DEFAULTS_DOMAIN = "org.cloneone.desktop.trial"


def default_trial(library_root: Path) -> Trial:
    """The trial as this computer keeps it: places for its records, one for the key.

    A Mac adds its Keychain and its preferences system to the two files; Windows
    has neither tool, so there the two files are the record.
    """
    public = load_public_key()
    support = support_dir()
    library_root = Path(library_root)
    stores = [
        JsonFileStore(support / "trial.json"),
        JsonFileStore(library_root / ".cloneone" / "state.json"),
    ]
    if not host.IS_WINDOWS:
        stores += [KeychainStore(KEYCHAIN_SERVICE), DefaultsStore(DEFAULTS_DOMAIN)]
    book = RecordBook(stores)
    return Trial(
        public_key=public,
        key_path=support / f"Trial Key{KEY_FILE_SUFFIX}",
        book=book,
        breadcrumbs=[index_path(library_root)],
        codes=load_codes(),
        # A built app always carries the public key; without it, it was altered.
        damaged=public is None and bool(getattr(sys, "frozen", False)),
    )


class KeyFileOpener(QObject):
    """Catches a trial key file opened from the Finder or File Explorer.

    macOS hands a double-clicked file to the application as a FileOpen event,
    and when the double-click is what launched CloneOne, that event can come
    before the window exists. Windows instead starts the app with the file's
    path as an argument, which ``add_from_arguments`` collects. Either way the
    files wait until the window asks for them.
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self.pending: list[Path] = []
        self._deliver = None

    def add_from_arguments(self, args) -> int:
        """Keep the trial key files named on the command line; return how many."""
        found = [Path(arg) for arg in args if Path(arg).suffix.lower() == KEY_FILE_SUFFIX]
        self.pending.extend(found)
        return len(found)

    def deliver_to(self, callback) -> int:
        """Send files to ``callback`` from now on; return how many were waiting."""
        self._deliver = callback
        waiting, self.pending = self.pending, []
        for path in waiting:
            callback(path)
        return len(waiting)

    def eventFilter(self, watched, event):
        if event.type() == QEvent.Type.FileOpen:
            path = Path(event.file())
            if path.suffix.lower() == KEY_FILE_SUFFIX:
                if self._deliver is None:
                    self.pending.append(path)
                else:
                    self._deliver(path)
                return True
        return False


class TrialButton(QToolButton):
    """The countdown at the right of the status bar; clicking it opens the key dialog."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("trialStatus")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setAutoRaise(True)

    def show_status(self, status: TrialStatus) -> None:
        self.setVisible(status.state is not State.OFF)
        self.setText(status.short_text())
        self.setToolTip(status.message)
        if self.property("level") != status.level:
            self.setProperty("level", status.level)
            # A changed property only restyles once the style is applied again.
            self.style().unpolish(self)
            self.style().polish(self)


class TrialKeyDialog(QDialog):
    """Paste a key, or open a key file, and use it on this Mac."""

    def __init__(self, trial: Trial, parent=None):
        super().__init__(parent)
        self.trial = trial
        self.setWindowTitle("CloneOne Trial Key")
        self.setMinimumWidth(480)
        layout = QVBoxLayout(self)
        status = trial.status()
        self.status_label = QLabel(status.message or "Enter your CloneOne trial key.")
        self.status_label.setWordWrap(True)
        layout.addWidget(self.status_label)
        explanation = QLabel(
            "A trial key works for 365 days from the first time it is used, on "
            f"{host.THIS_COMPUTER}. "
            "When the trial ends, your library stays as it is and can still be opened, viewed "
            "and exported."
        )
        explanation.setObjectName("muted")
        explanation.setWordWrap(True)
        layout.addWidget(explanation)
        self.key_field = QPlainTextEdit()
        self.key_field.setPlaceholderText("Type or paste your trial key here")
        self.key_field.setFixedHeight(90)
        layout.addWidget(self.key_field)
        self.problem_label = QLabel("")
        self.problem_label.setObjectName("trialProblem")
        self.problem_label.setStyleSheet(f"color: {COLOURS['urgent']};")
        self.problem_label.setWordWrap(True)
        self.problem_label.hide()
        layout.addWidget(self.problem_label)
        buttons = QHBoxLayout()
        self.open_button = QPushButton("Open Key File…")
        self.open_button.clicked.connect(self.open_key_file)
        buttons.addWidget(self.open_button)
        buttons.addStretch(1)
        close = QPushButton("Close")
        close.clicked.connect(self.reject)
        buttons.addWidget(close)
        self.use_button = QPushButton("Use Key")
        self.use_button.setDefault(True)
        self.use_button.clicked.connect(self.use_key)
        buttons.addWidget(self.use_button)
        layout.addLayout(buttons)

    def open_key_file(self) -> None:
        path, _filter = QFileDialog.getOpenFileName(
            self,
            "Open a CloneOne trial key",
            str(Path.home()),
            f"CloneOne trial keys (*{KEY_FILE_SUFFIX});;All files (*)",
        )
        if not path:
            return
        try:
            self.key_field.setPlainText(Path(path).read_text(encoding="utf-8", errors="replace"))
        except OSError as exc:
            self.show_problem(f"That file could not be read: {exc.strerror or exc}.")
            return
        self.use_key()

    def show_problem(self, text: str) -> None:
        self.problem_label.setText(text)
        self.problem_label.show()

    def use_key(self) -> None:
        try:
            self.trial.activate(self.key_field.toPlainText())
        except KeyRejected as problem:
            self.show_problem(str(problem))
            return
        except OSError as exc:
            self.show_problem(f"The key could not be saved: {exc.strerror or exc}.")
            return
        self.accept()
