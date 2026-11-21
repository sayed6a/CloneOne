"""Choosing the expression host, natively.

The catalogue, the alias matching and the taxonomy lookup are
``cloneone.services.expression_hosts``: this widget only asks and reports.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QRadioButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.tools.widgets import FormGroup, HelpNote
from cloneone.services.expression_hosts import host_choices, lookup_host_taxonomy, resolve_host

CUSTOM = "Custom expression host"
UNVALIDATED = (
    "Validate this custom host before optimization. Its category and profile have not been "
    "assigned."
)


class HostSelector(QWidget):
    """Recipient system, expression host, and a custom host checked against NCBI Taxonomy."""

    hostChanged = Signal()

    def __init__(self, *, default_system: str = "prokaryotic", parent=None):
        super().__init__(parent)
        # Each name stands over its own control at the left margin: the
        # category's long label used to push the host chooser across the page.
        column = QVBoxLayout(self)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(8)
        self._custom_result: dict | None = None
        self.prokaryotic = QRadioButton("Prokaryotic")
        self.eukaryotic = QRadioButton("Eukaryotic")
        (self.prokaryotic if default_system == "prokaryotic" else self.eukaryotic).setChecked(True)
        system_row = QWidget()
        system_layout = QHBoxLayout(system_row)
        system_layout.setContentsMargins(0, 0, 0, 0)
        system_layout.addWidget(self.prokaryotic)
        system_layout.addWidget(self.eukaryotic)
        system_layout.addStretch(1)
        column.addWidget(self._named("Recipient / expression host category", system_row))

        self.host_box = QComboBox()
        self.host_box.setMaximumWidth(FormGroup.CHOICE_WIDTH)
        self.host_box.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        column.addWidget(self._named("Expression host", self.host_box))

        self.custom_name = QLineEdit()
        self.custom_name.setPlaceholderText("Custom strain, cell line or organism")
        self.custom_species = QLineEdit()
        self.custom_species.setPlaceholderText("Scientific organism name for taxonomy lookup")
        self.validate_button = QPushButton("Validate custom host")
        self.validate_button.clicked.connect(self._validate_custom)
        self.custom_box = QWidget()
        custom_layout = QVBoxLayout(self.custom_box)
        custom_layout.setContentsMargins(0, 0, 0, 0)
        custom_layout.setSpacing(6)
        custom_layout.addWidget(self.custom_name)
        custom_layout.addWidget(self.custom_species)
        custom_layout.addWidget(self.validate_button)
        self.custom_box.hide()
        column.addWidget(self.custom_box)

        # What the chosen host means for the design waits behind a "?".
        self.explanation = HelpNote("", title="About this host")
        self.explanation_row = QWidget()
        explanation_layout = QHBoxLayout(self.explanation_row)
        explanation_layout.setContentsMargins(0, 0, 0, 0)
        explanation_layout.setSpacing(6)
        self.explanation_label = QLabel("What this host means for the design")
        self.explanation_label.setObjectName("muted")
        explanation_layout.addWidget(self.explanation)
        explanation_layout.addWidget(self.explanation_label)
        explanation_layout.addStretch(1)
        column.addWidget(self.explanation_row)

        self.prokaryotic.toggled.connect(self._fill_hosts)
        self.host_box.currentIndexChanged.connect(self._on_host_changed)
        self._fill_hosts()

    @staticmethod
    def _named(label: str, field: QWidget) -> QWidget:
        """The name over the control it names, both at the left margin."""

        holder = QWidget()
        stack = QVBoxLayout(holder)
        stack.setContentsMargins(0, 0, 0, 0)
        stack.setSpacing(3)
        caption = QLabel(label)
        caption.setStyleSheet("border: 0; font-size: 12px;")
        stack.addWidget(caption)
        line = QHBoxLayout()
        line.setContentsMargins(0, 0, 0, 0)
        line.addWidget(field)
        line.addStretch(1)
        stack.addLayout(line)
        return holder

    # -- state -------------------------------------------------------------

    def system(self) -> str:
        return "prokaryotic" if self.prokaryotic.isChecked() else "eukaryotic"

    def _fill_hosts(self) -> None:
        self.host_box.blockSignals(True)
        self.host_box.clear()
        for name in host_choices(self.system()):
            self.host_box.addItem(name)
        self.host_box.addItem(CUSTOM)
        self.host_box.setCurrentIndex(0)
        self.host_box.blockSignals(False)
        self._custom_result = None
        self._on_host_changed()

    def _on_host_changed(self) -> None:
        is_custom = self.host_box.currentText() == CUSTOM
        self.custom_box.setVisible(is_custom)
        if is_custom:
            self._custom_result = None
        self._describe()
        self.hostChanged.emit()

    def _validate_custom(self) -> None:
        name = self.custom_name.text().strip()
        try:
            if not name:
                raise ValueError("Enter the custom strain or cell-line name.")
            result = resolve_host(name, self.system())
            if result["status"] != "resolved":
                scientific = self.custom_species.text().strip() or name
                result = resolve_host(
                    name, self.system(), taxonomy=lookup_host_taxonomy(scientific)
                )
            self._custom_result = result
        except (ValueError, KeyError, TypeError, RuntimeError) as exc:
            self._custom_result = None
            self.explanation.setText(str(exc))
            self.hostChanged.emit()
            return
        except Exception:  # noqa: BLE001 - the lookup needs the network; say so plainly.
            self._custom_result = None
            self.explanation.setText(
                "Taxonomy validation is unavailable. Enter a known host alias or retry the name "
                "lookup later."
            )
            self.hostChanged.emit()
            return
        self._describe()
        self.hostChanged.emit()

    def recipient(self) -> dict:
        """The host as the science expects it, resolved or explicitly unresolved."""
        chosen = self.host_box.currentText()
        if chosen != CUSTOM:
            return resolve_host(chosen, self.system())
        if self._custom_result is not None:
            return self._custom_result
        name = self.custom_name.text().strip()
        return {
            "status": "unresolved",
            "name": name or chosen,
            "requested_name": name,
            "system": self.system(),
            "group": "Custom / unknown",
            "profile": "",
            "genetic_code": 11 if self.system() == "prokaryotic" else 1,
        }

    def _describe(self) -> None:
        recipient = self.recipient()
        if recipient.get("status") != "resolved":
            self.explanation.setText(UNVALIDATED)
            return
        text = recipient.get("explanation", "")
        if recipient.get("note"):
            text = f"{text}\n{recipient['note']}"
        self.explanation.setText(text)
