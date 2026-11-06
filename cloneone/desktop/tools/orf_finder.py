"""ORF Finder as a native screen.

Every number comes from ``cloneone.services.orf_analysis``; the table rows and
the exported files come from ``cloneone.services.orf_exports``, the same
functions the Streamlit page uses, so both produce identical output.
"""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QComboBox, QLabel, QPushButton, QSpinBox

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, ResultTable, SequenceBox
from cloneone.security import guarded_operation
from cloneone.services.orf_analysis import (
    OrfSettings,
    SequenceClass,
    StartCodonPolicy,
    analyze_orfs,
    genetic_code_choices,
)
from cloneone.services.orf_exports import (
    candidate_csv,
    candidate_dna_fasta,
    candidate_table_rows,
)
from cloneone.services.rna_analysis import lightweight_rna_detection

METHOD = (
    "<b>Method, coordinates and limitations</b><br>"
    "&bull; Internal coordinates are <b>0-based half-open</b>; displayed and exported coordinates "
    "are <b>1-based inclusive</b>.<br>"
    "&bull; CDS length excludes a terminal stop codon; ORF span and displayed end coordinates "
    "include it.<br>"
    "&bull; Alternative initiators use the selected NCBI table and are translated as methionine at "
    "initiation.<br>"
    "&bull; Regulatory context lists only identified features with assigned coordinates."
)
RNA_WARNING = (
    "RNA sequence or RNA-gene evidence was detected. ORF Finder is designed primarily for "
    "protein-coding DNA; ORF-like stretches can occur inside functional RNA genes and should not "
    "automatically be interpreted as CDSs."
)
RNA_ALPHABET_NOTE = (
    "RNA-alphabet input is not run through the DNA ORF engine. Use RNA Expression Cloning for "
    "RNA-specific expression design instead."
)


class OrfFinderScreen(ToolScreen):
    route = "orf-finder"
    title = "ORF Finder"
    description = (
        "Enumerate candidate open reading frames across +1, +2, +3, −1, −2 and −3. "
        "ORF boundaries are direct calculations; ranking and regulatory context do not confirm "
        "gene expression."
    )
    run_label = "Run six-frame ORF analysis"
    method_text = METHOD

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  ORF analysis settings")
        self.class_box = QComboBox()
        for item in SequenceClass:
            if item is not SequenceClass.UNRESOLVED:
                self.class_box.addItem(item.value, item)
        group.add_row("Sequence type", self.class_box)

        self.code_box = QComboBox()
        choices = genetic_code_choices()
        for table_id, label in choices.items():
            self.code_box.addItem(label, table_id)
        self.code_box.setCurrentIndex(max(0, self.code_box.findData(11)))
        group.add_row("NCBI genetic code", self.code_box)

        self.policy_box = QComboBox()
        for item in StartCodonPolicy:
            self.policy_box.addItem(item.value, item)
        self.policy_box.setCurrentIndex(
            max(0, self.policy_box.findData(StartCodonPolicy.TABLE_STARTS))
        )
        group.add_row("Start codons", self.policy_box)

        self.minimum_length = QSpinBox()
        self.minimum_length.setRange(1, 10000)
        self.minimum_length.setValue(1)
        group.add_row("Minimum protein length (aa)", self.minimum_length)

        self.partial_check = QCheckBox("Include partial ORFs at the sequence ends")
        self.partial_check.setChecked(True)
        group.add_widget(self.partial_check)

    def read_settings(self) -> OrfSettings:
        return OrfSettings(
            sequence_class=self.class_box.currentData(),
            genetic_code=int(self.code_box.currentData()),
            start_codon_policy=self.policy_box.currentData(),
            minimum_protein_length=self.minimum_length.value(),
            include_partial_orfs=self.partial_check.isChecked(),
        )

    # -- the input ---------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        detection = lightweight_rna_detection(document)
        if detection.get("is_rna_like"):
            self.notice.warn(
                f"{RNA_WARNING}\nRNA evidence: {detection.get('rna_class') or 'RNA'} — "
                f"{detection.get('subtype') or 'unresolved'} · {detection.get('confidence')} · "
                f"{detection.get('reason')}"
            )
        if document.molecule_type is not MoleculeType.DNA:
            self.notice.warn(RNA_ALPHABET_NOTE)
            self.run_bar.set_ready(False, "ORF Finder runs on DNA.")
            return
        self.run_bar.set_ready(True, "")

    # -- running -----------------------------------------------------------

    def running_text(self) -> str:
        return "Scanning six reading frames…"

    def run(self, document, settings):
        with guarded_operation("orf_analysis", document.length):
            return analyze_orfs(document, settings)

    # -- results -----------------------------------------------------------

    def show_results(self, envelope) -> None:
        classification = envelope.results["classification"]
        self.classification_label = QLabel(
            f"Sequence type: {classification['resolved']} · {classification['confidence']} · "
            f"Basis: {classification['basis']}"
        )
        self.classification_label.setObjectName("muted")
        self.classification_label.setWordWrap(True)
        self.add_result_widget(self.classification_label)
        for warning in envelope.warnings:
            self.notice.warn(warning)

        self.table = ResultTable(empty_text="No ORF candidates were found with these settings.")
        self.table.rowSelected.connect(lambda _row: self._show_candidate())
        self.add_result_widget(self.table)
        self.table.show_rows(candidate_table_rows(envelope, show_protein_length=False))

        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.sequence_box = SequenceBox()
        self.add_result_section("Selected ORF sequence", self.sequence_box, shown=True)
        self.translate_button = QPushButton("Send selected ORF to Translate")
        self.translate_button.setObjectName("primary")
        self.translate_button.setEnabled(False)
        self.translate_button.clicked.connect(self._send_to_translate)
        self.add_result_widget(self.translate_button)

        self.method_box.setText(METHOD + self._reference_lines(envelope))
        if envelope.results["candidates"]:
            self.table.select_row(0)
            self.add_save_button(
                "Save ORF candidates as CSV to library",
                lambda: ToolOutput(
                    data=candidate_csv(self.result).encode("utf-8"),
                    file_name=f"{self.document.name}_orf_candidates.csv",
                    mime="text/csv",
                ),
            )
            self.add_save_button(
                "Save selected ORF DNA as FASTA to library",
                lambda: ToolOutput(
                    data=candidate_dna_fasta(self.document, self.selected_candidate()).encode(
                        "utf-8"
                    ),
                    file_name=(
                        f"{self.document.name}_{self.selected_candidate()['candidate_id']}.fasta"
                    ),
                    mime="text/plain",
                ),
            )

    @staticmethod
    def _reference_lines(envelope) -> str:
        if not envelope.references:
            return ""
        links = "".join(
            f"<br>&bull; <a href='{reference.url}'>{reference.title}</a>"
            for reference in envelope.references
        )
        return f"<br><br><b>References</b>{links}"

    def selected_candidate(self) -> dict | None:
        row = self.table.selected_row()
        if row is None:
            return None
        return next(
            (
                candidate
                for candidate in self.result.results["candidates"]
                if candidate["candidate_id"] == row["Candidate"]
            ),
            None,
        )

    def _show_candidate(self) -> None:
        candidate = self.selected_candidate()
        if candidate is None:
            return
        self.metrics.show_metrics(
            [
                ("CDS length", f"{candidate['cds_length_nt']:,} nt"),
                ("Protein", f"{candidate['protein_length_aa']:,} aa"),
                ("Start codon", candidate["start_codon"] or "Partial"),
                ("Stop codon", candidate["stop_codon"] or "Partial"),
                ("Frame", str(candidate["frame"])),
            ]
        )
        self.sequence_box.set_sequence(candidate["dna_sequence"])
        complete = bool(candidate.get("start_complete") and candidate.get("stop_complete"))
        self.translate_button.setEnabled(complete)
        self.translate_button.setToolTip(
            ""
            if complete
            else "Select a complete methionine-start-to-stop ORF before proceeding to Translate."
        )

    def _send_to_translate(self) -> None:
        candidate = self.selected_candidate()
        if candidate is None:
            return
        self.handoffRequested.emit(
            "dna-translation",
            {
                "item_id": self.item_id,
                "candidate_id": candidate["candidate_id"],
                "settings": self.read_settings(),
                "envelope": self.result,
            },
        )
