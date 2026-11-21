"""One user-supplied design component: its name, its source and its DNA.

CloneOne bundles no parts database, so every component of a design is typed
in or pasted here. The editor only reads what it is given: it parses the DNA
with the same function the web page uses and reports the same error.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.theme import COLOURS
from cloneone.desktop.tools.widgets import (
    SECTION_HEADING_STYLE,
    SEQUENCE_INPUT_HEIGHT,
    HelpNote,
)
from cloneone.services.plasmid_design import custom_component
from cloneone.services.sequence_io import parse_single_nucleotide_input

UNVERIFIED_SOURCE = "user-supplied; provenance not independently verified"


class ComponentEditor(QFrame):
    """A name, a source and a DNA box for one component of a design."""

    changed = Signal()

    def __init__(
        self,
        *,
        label: str,
        category: str,
        required: bool,
        note: str = "",
        parent: QWidget | None = None,
    ):
        super().__init__(parent)
        self.label = str(label)
        self.category = str(category)
        self.required = bool(required)
        self.error = ""
        self.setObjectName("componentEditor")
        self.setStyleSheet(
            f"QFrame#componentEditor {{ border: 1px solid {COLOURS['line_soft']};"
            " border-radius: 6px; }"
        )

        self.title_label = QLabel(f"{self.label}{' (required)' if required else ' (optional)'}")
        self.title_label.setStyleSheet(SECTION_HEADING_STYLE)
        self.name_field = QLineEdit(self.label)
        self.source_field = QLineEdit()
        self.source_field.setPlaceholderText("Source or accession")
        self.sequence_box = QTextEdit()
        self.sequence_box.setAcceptRichText(False)
        self.sequence_box.setFixedHeight(SEQUENCE_INPUT_HEIGHT)
        self.sequence_box.setPlaceholderText(f"{self.label} DNA sequence")
        self.message = QLabel("")
        self.message.setWordWrap(True)
        # The same red the notice bar writes an error in.
        self.message.setStyleSheet("color: #B3261E; font-size: 11px; border: 0;")
        self.message.hide()

        fields = QGridLayout()
        fields.setContentsMargins(0, 0, 0, 0)
        fields.setHorizontalSpacing(10)
        fields.setVerticalSpacing(4)
        name_caption = QLabel("Name")
        source_caption = QLabel("Source or accession")
        for caption in (name_caption, source_caption):
            caption.setStyleSheet("border: 0; font-size: 11px;")
        fields.addWidget(name_caption, 0, 0)
        fields.addWidget(source_caption, 0, 1)
        fields.addWidget(self.name_field, 1, 0)
        fields.addWidget(self.source_field, 1, 1)

        # What the component is waits behind a "?" beside its name.
        self.help_note = HelpNote(note, title=self.label)
        heading = QHBoxLayout()
        heading.setContentsMargins(0, 0, 0, 0)
        heading.setSpacing(6)
        heading.addWidget(self.title_label)
        heading.addWidget(self.help_note)
        heading.addStretch(1)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 8)
        layout.setSpacing(5)
        layout.addLayout(heading)
        layout.addLayout(fields)
        layout.addWidget(self.sequence_box)
        layout.addWidget(self.message)

        # textChanged carries the new text; this signal carries nothing.
        self.sequence_box.textChanged.connect(self.changed.emit)
        self.name_field.textChanged.connect(lambda _text: self.changed.emit())

    # -- what the editor holds ---------------------------------------------

    def sequence_text(self) -> str:
        return self.sequence_box.toPlainText().strip()

    def is_empty(self) -> bool:
        return not self.sequence_text()

    def set_sequence(self, text: str) -> None:
        self.sequence_box.setPlainText(str(text))

    def clear(self) -> None:
        self.name_field.setText(self.label)
        self.source_field.clear()
        self.sequence_box.clear()
        self._show_error("")

    def component(self, *, host: str, orientation: str = "forward"):
        """The design component, or None when the box is empty.

        Raises ``ValueError`` with the message the web page shows when the
        DNA cannot be read.
        """

        text = self.sequence_text()
        if not text:
            self._show_error("")
            return None
        name = self.name_field.text().strip() or self.label
        sequence, record = parse_single_nucleotide_input(text, name=name)
        self._show_error("")
        return custom_component(
            name=str((record or {}).get("name") or name),
            category=self.category,
            sequence=sequence,
            orientation=orientation,
            hosts=(host,),
            source=self.source_field.text().strip() or UNVERIFIED_SOURCE,
        )

    def check(self, *, host: str) -> bool:
        """True when this editor is satisfied: filled and readable, or optional."""

        try:
            component = self.component(host=host)
        except ValueError as exc:
            self._show_error(str(exc))
            return False
        if component is None:
            return not self.required
        return True

    def _show_error(self, text: str) -> None:
        self.error = str(text)
        self.message.setText(self.error)
        self.message.setVisible(bool(self.error))
