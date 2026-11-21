"""Translate as a native screen.

The six frames come from ``cloneone.services.translation``; the CSV and the
selected frame's FASTA are the same bytes the web page offers.
"""

from __future__ import annotations

from PySide6.QtWidgets import QComboBox, QLabel

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, SequenceBox
from cloneone.security import guarded_operation
from cloneone.services.orf_analysis import genetic_code_choices
from cloneone.services.rna_analysis import lightweight_rna_detection
from cloneone.services.translation import (
    frame_protein_fasta,
    six_frame_translation_csv,
    six_frame_translation_result,
)

METHOD = (
    "<b>Evidence and calculation notes</b><br>"
    "&bull; Each slot is the direct translation of one reading frame: ATG is represented as M, "
    "stop codons as *, and unresolved ambiguous codons as X.<br>"
    "&bull; Frames are not ranked. Selecting a frame only chooses which translation to hand on.<br>"
    "&bull; No ORF ranking or protein report is performed here."
)
RNA_WARNING = (
    "RNA sequence or RNA-gene evidence was detected. A direct six-frame translation of a "
    "functional RNA gene does not mean the RNA is protein-coding."
)


class TranslateScreen(ToolScreen):
    route = "dna-translation"
    title = "Translate"
    description = (
        "Translate a nucleotide sequence directly in all six reading frames. No ORF ranking or "
        "protein report is performed here."
    )
    run_label = "Translate six reading frames"
    method_text = METHOD

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Translation settings")
        self.code_box = QComboBox()
        for table_id, label in genetic_code_choices().items():
            self.code_box.addItem(label, table_id)
        self.code_box.setCurrentIndex(max(0, self.code_box.findData(11)))
        group.add_stacked("NCBI genetic code", self.code_box)

    def read_settings(self) -> int:
        return int(self.code_box.currentData())

    def on_item_loaded(self, document) -> None:
        if lightweight_rna_detection(document).get("is_rna_like"):
            self.notice.warn(RNA_WARNING)
        if document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}:
            self.run_bar.set_ready(False, "Translate runs on DNA or RNA.")
            return
        self.run_bar.set_ready(True, "")

    def running_text(self) -> str:
        return "Translating six reading frames…"

    def run(self, document, genetic_code):
        with guarded_operation("translation", document.length):
            return six_frame_translation_result(document, genetic_code=genetic_code)

    def show_results(self, envelope) -> None:
        caption = QLabel(
            "Each slot is the direct translation of one reading frame. ATG is represented as M, "
            "stop codons as *, and unresolved ambiguous codons as X."
        )
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        self.add_result_widget(caption)

        self.frame_box = QComboBox()
        for frame in envelope.results.get("six_frames", []):
            self.frame_box.addItem(f"Frame {frame['frame']}", frame["frame"])
        self.frame_box.currentIndexChanged.connect(lambda _index: self._show_frame())
        self.add_result_widget(self.frame_box)
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.sequence_box = SequenceBox(block=10, per_line=60)
        self.add_result_section("Protein of the selected frame", self.sequence_box, shown=True)
        self._show_frame()

        self.add_save_button(
            "Save all six-frame protein sequences as CSV to library",
            lambda: ToolOutput(
                data=six_frame_translation_csv(self.document, self.result).encode("utf-8"),
                file_name=f"{self.document.name}_all_six_frames.csv",
                mime="text/csv",
            ),
        )
        self.add_save_button(
            "Save selected frame protein as FASTA to library",
            lambda: ToolOutput(
                data=frame_protein_fasta(self.document, self.selected_frame()).encode("utf-8"),
                file_name=f"{self.document.name}_{self.selected_frame()['frame']}_protein.faa",
                mime="text/plain",
            ),
        )

    def selected_frame(self) -> dict | None:
        wanted = self.frame_box.currentData()
        return next(
            (
                frame
                for frame in self.result.results.get("six_frames", [])
                if frame["frame"] == wanted
            ),
            None,
        )

    def _show_frame(self) -> None:
        frame = self.selected_frame()
        if frame is None:
            return
        self.metrics.show_metrics(
            [
                ("Frame", str(frame["frame"])),
                ("Complete codons", f"{int(frame.get('codon_count', 0)):,}"),
                ("Protein length", f"{len(str(frame.get('protein_sequence') or '')):,} aa"),
                ("Stop symbols (*)", f"{str(frame.get('protein_sequence') or '').count('*'):,}"),
            ]
        )
        self.sequence_box.set_sequence(str(frame.get("protein_sequence") or ""))
