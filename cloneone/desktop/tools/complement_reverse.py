"""Complement and Reverse as a native screen.

The sequences come from ``cloneone.services.sequence_operations``, the same
IUPAC rules and the same FASTA export the web page uses.
"""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QLabel

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    SECTION_HEADING_STYLE,
    SequenceBox,
)
from cloneone.services.sequence_operations import (
    SequenceOperation,
    fasta_export,
    run_sequence_operations,
)

METHOD = (
    "<b>Evidence and coordinate notes</b><br>"
    "&bull; Internal intervals use <b>0-based half-open</b> coordinates; shown and exported "
    "intervals use <b>1-based inclusive</b> coordinates.<br>"
    "&bull; Reverse and reverse-complement results carry an explicit reversed-coordinate "
    "transform.<br>"
    "&bull; Source annotations remain preserved on the input record. They are not silently copied "
    "to transformed output records.<br>"
    "&bull; Results are direct calculations, not model predictions."
)


class ComplementReverseScreen(ToolScreen):
    route = "reverse-complement"
    title = "Complement and Reverse"
    description = (
        "Create a complement, reverse, or reverse-complement sequence using exact IUPAC "
        "nucleotide rules. Select one or more operations; none runs automatically."
    )
    run_label = "Run selected operations"
    method_text = METHOD

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Select operations")
        self.operation_checks: dict[SequenceOperation, QCheckBox] = {}
        for operation in SequenceOperation:
            check = QCheckBox(operation.value)
            check.toggled.connect(self._update_ready)
            group.add_widget(check)
            self.operation_checks[operation] = check
        hint = QLabel("Choose any one, two, or all three operations.")
        hint.setObjectName("muted")
        group.add_widget(hint)

    def read_settings(self) -> list[str]:
        return [
            operation.value
            for operation, check in self.operation_checks.items()
            if check.isChecked()
        ]

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, "Complement and Reverse runs on DNA.")
            return
        self._update_ready()

    def _update_ready(self) -> None:
        if self.document is None or self.document.molecule_type is not MoleculeType.DNA:
            return
        chosen = self.read_settings()
        self.run_bar.set_ready(bool(chosen), "" if chosen else "Select an operation to run.")

    def running_text(self) -> str:
        return "Applying the selected operations…"

    def run(self, document, settings):
        return run_sequence_operations(document, settings)

    def show_results(self, envelope) -> None:
        for row in envelope.results["operations"]:
            operation = SequenceOperation(row["operation"])
            heading = QLabel(f"{operation.value} · {len(row['output_sequence']):,} nt")
            heading.setStyleSheet(SECTION_HEADING_STYLE)
            self.add_result_widget(heading)
            box = SequenceBox()
            box.set_sequence(row["output_sequence"])
            self.add_result_widget(box)
            self.add_save_button(
                f"Save {operation.value.lower()} sequence as FASTA to library",
                lambda row=row, operation=operation: ToolOutput(
                    data=fasta_export(self.document.name, operation, row["output_sequence"]).encode(
                        "utf-8"
                    ),
                    file_name=f"{self.document.name}_{operation.name.lower()}.fasta",
                    mime="text/plain",
                ),
            )
        if envelope.references:
            reference = envelope.references[0]
            self.method_box.setText(
                f"{METHOD}<br><br>Reference: <a href='{reference.url}'>{reference.title}</a>"
                f" · DOI <code>{reference.doi}</code>"
            )
