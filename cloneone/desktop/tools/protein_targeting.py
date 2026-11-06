"""Protein Targeting & Secretion Analysis as a native screen.

The findings are the ones ``cloneone.services.eukaryotic_analysis`` reports:
exact motif matches and one declared hydrophobic-window heuristic. They are
candidates for review, not a localization prediction.
"""

from __future__ import annotations

from PySide6.QtWidgets import QComboBox, QLabel

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, ResultTable
from cloneone.security import guarded_operation
from cloneone.services.eukaryotic_analysis import (
    EUKARYOTIC_HOST_PROFILES,
    analyze_protein_targeting,
    protein_targeting_csv,
    targeting_finding_rows,
)

METHOD = (
    "<b>Evidence and calculation notes</b><br>"
    "&bull; Exact N-X-S/T, C-terminal retention/PTS1-like and basic-cluster motifs are reported "
    "together with a declared hydrophobic-window heuristic.<br>"
    "&bull; Full signal-peptide cleavage and localization prediction require validated external "
    "models; nothing here replaces them.<br>"
    "&bull; The host profile records the intended biological context. It does not supply evidence "
    "and does not turn a motif into a confirmed signal."
)
NOT_PROTEIN = "Targeting analysis runs on a protein sequence."
NO_FINDINGS = (
    "No motif represented by the current transparent screen was detected. Absence of these "
    "simple motifs does not establish cytosolic localization or lack of processing."
)


class ProteinTargetingScreen(ToolScreen):
    route = "protein-targeting"
    title = "Protein Targeting & Secretion Analysis"
    description = (
        "Screen a protein for transparent targeting and processing motifs. Results are "
        "candidates for review, not model-based localization or experimental evidence."
    )
    run_label = "Analyze targeting and secretion motifs"
    method_text = METHOD

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Host context")
        self.host_box = QComboBox()
        for name in EUKARYOTIC_HOST_PROFILES:
            self.host_box.addItem(name, name)
        self.host_box.currentIndexChanged.connect(lambda _index: self._show_profile())
        group.add_row("Eukaryotic host profile", self.host_box)
        self.profile_note = QLabel("")
        self.profile_note.setObjectName("muted")
        self.profile_note.setWordWrap(True)
        group.add_widget(self.profile_note)
        self._show_profile()

    def _show_profile(self) -> None:
        profile = EUKARYOTIC_HOST_PROFILES[str(self.host_box.currentData())]
        self.profile_note.setText(str(profile.get("description") or ""))

    def read_settings(self) -> str:
        return str(self.host_box.currentData())

    def host_profile(self) -> str:
        return self.read_settings()

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.PROTEIN:
            self.run_bar.set_ready(False, NOT_PROTEIN)
            return
        self.run_bar.set_ready(True, "")

    def running_text(self) -> str:
        return "Screening targeting and processing motifs…"

    def run(self, document, host_profile):
        with guarded_operation("protein_targeting", document.length):
            return analyze_protein_targeting(document, host_profile=host_profile)

    def show_results(self, envelope) -> None:
        summary = envelope.results["summary"]
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(
            [
                ("Protein length", f"{int(summary['protein_length_aa']):,} aa"),
                ("Motif/region findings", str(summary["finding_count"])),
                ("Host profile", str(summary["host_profile"])),
            ]
        )
        for warning in envelope.warnings:
            self.notice.warn(warning)

        self.findings_table = ResultTable(empty_text=NO_FINDINGS)
        self.add_result_section("Targeting findings", self.findings_table, shown=True)
        rows = targeting_finding_rows(envelope)
        self.findings_table.show_rows(rows)
        if not rows:
            self.notice.inform(NO_FINDINGS)

        self.method_box.setText(METHOD + self._reference_lines(envelope))
        self.add_save_button(
            "Save targeting analysis as CSV to library",
            lambda: ToolOutput(
                data=protein_targeting_csv(self.result).encode("utf-8"),
                file_name=f"{self.document.name}_targeting_analysis.csv",
                mime="text/csv",
            ),
        )

    @staticmethod
    def _reference_lines(envelope) -> str:
        if not envelope.references:
            return ""
        links = "".join(
            f"<br>&bull; <a href='{reference.url}'>{reference.citation or reference.title}</a>"
            for reference in envelope.references
        )
        return f"<br><br><b>References</b>{links}"
