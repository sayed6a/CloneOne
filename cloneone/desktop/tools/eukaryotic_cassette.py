"""Eukaryotic Expression Cassette Validator as a native screen.

The checks come from ``cloneone.services.eukaryotic_analysis`` and are
purpose-aware: a transient, integrating, episomal/shuttle or baculovirus
transfer construct is held to different requirements. Only coordinate-assigned
annotations count as identified modules.
"""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QComboBox, QLabel

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, ResultTable
from cloneone.security import guarded_operation
from cloneone.services.eukaryotic_analysis import (
    EUKARYOTIC_EXPRESSION_MODES,
    EUKARYOTIC_HOST_PROFILES,
    cassette_check_rows,
    cassette_module_rows,
    eukaryotic_cassette_csv,
    validate_eukaryotic_cassette,
)

INTEGRATING_MODE = "Stable/integrating construct"
METHOD = (
    "<b>Evidence and calculation notes</b><br>"
    "&bull; Validation is purpose-aware: transient, integrating, episomal/shuttle and "
    "baculovirus-transfer contexts use different requirements.<br>"
    "&bull; A classical MCS is never required automatically. Episomal maintenance is checked "
    "only for episomal/shuttle mode; an integrating construct does not require a eukaryotic "
    "origin solely because it integrates.<br>"
    "&bull; Results depend on the imported labels and coordinates of the file you opened, and "
    "require expert review."
)
SCOPE_NOTE = (
    "A classical MCS is never required automatically. Episomal maintenance is checked only for "
    "episomal/shuttle mode; an integrating construct does not require a eukaryotic origin "
    "solely because it integrates."
)
NOT_DNA = "Cassette validation runs on a DNA vector or cassette."


class EukaryoticCassetteScreen(ToolScreen):
    route = "eukaryotic-cassette-validator"
    title = "Eukaryotic Expression Cassette Validator"
    description = (
        "Review an annotated mammalian, insect or yeast vector according to its intended "
        "expression mode. Only coordinate-assigned user annotations are treated as identified "
        "modules."
    )
    run_label = "Validate expression cassette"
    method_text = METHOD

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Host and vector context")
        self.host_box = QComboBox()
        for name in EUKARYOTIC_HOST_PROFILES:
            self.host_box.addItem(name, name)
        self.host_box.currentIndexChanged.connect(lambda _index: self._show_profile())
        group.add_row("Eukaryotic host profile", self.host_box)
        self.profile_note = QLabel("")
        self.profile_note.setObjectName("muted")
        self.profile_note.setWordWrap(True)
        group.add_widget(self.profile_note)

        self.mode_box = QComboBox()
        for mode in EUKARYOTIC_EXPRESSION_MODES:
            self.mode_box.addItem(mode, mode)
        self.mode_box.currentIndexChanged.connect(lambda _index: self._follow_mode())
        group.add_row("Expression/vector mode", self.mode_box)

        self.bacterial_check = QCheckBox("Require bacterial propagation module")
        self.bacterial_check.setToolTip(
            "Checks for an annotated bacterial origin and bacterial selection marker."
        )
        group.add_widget(self.bacterial_check)
        self.selection_check = QCheckBox("Require final-host selection marker")
        group.add_widget(self.selection_check)

        scope = QLabel(SCOPE_NOTE)
        scope.setObjectName("muted")
        scope.setWordWrap(True)
        group.add_widget(scope)
        self._show_profile()
        self._follow_mode()

    def _show_profile(self) -> None:
        profile = EUKARYOTIC_HOST_PROFILES[str(self.host_box.currentData())]
        self.profile_note.setText(str(profile.get("description") or ""))

    def _follow_mode(self) -> None:
        """Bacterial propagation is expected except for an integrating construct.

        The web page sets the same default from the chosen mode. Changing the
        mode moves the box with it, and the person can still override it.
        """

        self.bacterial_check.setChecked(self.expression_mode() != INTEGRATING_MODE)

    def expression_mode(self) -> str:
        return str(self.mode_box.currentData())

    def host_profile(self) -> str:
        return str(self.host_box.currentData())

    def read_settings(self) -> dict:
        return {
            "host_profile": self.host_profile(),
            "expression_mode": self.expression_mode(),
            "require_bacterial_propagation": self.bacterial_check.isChecked(),
            "require_target_selection": self.selection_check.isChecked(),
        }

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, NOT_DNA)
            return
        self.run_bar.set_ready(True, "")

    def running_text(self) -> str:
        return "Validating the expression cassette…"

    def run(self, document, settings):
        with guarded_operation("eukaryotic_cassette", document.length):
            return validate_eukaryotic_cassette(document, **settings)

    def show_results(self, envelope) -> None:
        summary = envelope.results["summary"]
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(
            [
                ("Length", f"{int(summary['sequence_length_bp']):,} bp"),
                ("Identified modules", str(summary["identified_module_count"])),
                ("Missing checks", str(summary["missing_check_count"])),
                ("Status", str(summary["status"])),
            ]
        )
        for warning in envelope.warnings:
            self.notice.warn(warning)

        self.checks_table = ResultTable(empty_text="This mode asks for no checks.")
        self.add_result_section("Validation checks", self.checks_table, shown=True)
        self.checks_table.show_rows(cassette_check_rows(envelope))

        self.modules_table = ResultTable(
            empty_text="No coordinate-assigned module was identified in this file."
        )
        self.add_result_section("Identified modules", self.modules_table)
        self.modules_table.show_rows(cassette_module_rows(envelope))

        self.method_box.setText(METHOD + self._reference_lines(envelope))
        self.add_save_button(
            "Save cassette validation as CSV to library",
            lambda: ToolOutput(
                data=eukaryotic_cassette_csv(self.result).encode("utf-8"),
                file_name=f"{self.document.name}_cassette_validation.csv",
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
