"""CRISPR-Cas Guide RNA and PAM Site Finder as a native screen.

The guides, the effector rules and the local off-target screen come from
``cloneone.services.crispr_design`` and ``cloneone.services.crispr_rules``.
"""

from __future__ import annotations

from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, ResultTable
from cloneone.security import guarded_operation
from cloneone.services.crispr_design import (
    analyze_crispr_off_targets,
    find_guides,
    guide_csv,
    guide_rows,
    off_target_csv,
    validate_target_region,
)
from cloneone.services.crispr_rules import (
    crispr_systems,
    effector_label,
    effector_rules,
    get_effector_rule,
)

METHOD = (
    "<b>Evidence and limitations</b><br>"
    "&bull; Ranking uses only the number of explicit warning flags and distance from 50% GC. It "
    "is not an experimental activity score.<br>"
    "&bull; Computational sequence matches do not guarantee cleavage, activity, specificity or "
    "safety. The local screen is not a clinical, regulatory or genome-wide validation method.<br>"
    "&bull; Only strict native-PAM candidates that lie fully inside the chosen region are listed; "
    "CloneOne does not append a scaffold or direct-repeat sequence."
)


class CrisprGuideFinderScreen(ToolScreen):
    route = "crispr-guide-finder"
    title = "CRISPR-Cas Guide RNA and PAM Finder"
    description = (
        "Find strict native-PAM DNA guide candidates on both strands, inspect expected cleavage "
        "coordinates and run an optional local mismatch screen against background sequences."
    )
    run_label = "Generate guide candidates"
    method_text = METHOD

    def __init__(self, store, item_id=None, parent=None):
        self.backgrounds: list = []
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        target = self.add_settings_group("2  Target region and effector")
        self.start = QSpinBox()
        self.end = QSpinBox()
        for box in (self.start, self.end):
            box.setRange(1, 1_000_000_000)
            box.valueChanged.connect(lambda _value: self._update_ready())
        target.add_pair(
            ("Target start (1-based)", self.start),
            ("end (inclusive)", self.end),
        )

        self.system_box = QComboBox()
        self.system_box.addItems(list(crispr_systems()))
        self.system_box.currentIndexChanged.connect(lambda _index: self._fill_effectors())
        target.add_row("CRISPR system", self.system_box)
        self.effector_box = QComboBox()
        self.effector_box.currentIndexChanged.connect(lambda _index: self._on_effector())
        target.add_row("Native DNA-targeting effector", self.effector_box)
        self.rule_note = QLabel("")
        self.rule_note.setObjectName("muted")
        self.rule_note.setWordWrap(True)
        target.add_widget(self.rule_note)

        settings = self.add_settings_group("3  Guide settings")
        self.guide_length = QComboBox()
        settings.add_row("Guide spacer length (nt)", self.guide_length)
        self.minimum_gc = QDoubleSpinBox()
        self.minimum_gc.setRange(0.0, 100.0)
        self.minimum_gc.setValue(30.0)
        self.maximum_gc = QDoubleSpinBox()
        self.maximum_gc.setRange(0.0, 100.0)
        self.maximum_gc.setValue(70.0)
        for box in (self.minimum_gc, self.maximum_gc):
            box.valueChanged.connect(lambda _value: self._update_ready())
        settings.add_pair(
            ("GC warning threshold (%), minimum", self.minimum_gc),
            ("maximum", self.maximum_gc),
        )

        screen = self.add_settings_group("4  Local off-target screen (optional)")
        caption = QLabel(
            "Choose background sequences from your library, then screen the guides you select in "
            "the results. Nothing is sent to a remote database."
        )
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        screen.add_widget(caption)
        self.total_mismatches = QSpinBox()
        self.total_mismatches.setRange(0, 4)
        self.total_mismatches.setValue(4)
        self.total_mismatches.valueChanged.connect(self._limit_seed)
        self.seed_mismatches = QSpinBox()
        self.seed_mismatches.setRange(0, 4)
        self.seed_mismatches.setValue(2)
        screen.add_pair(
            ("Maximum mismatches, total", self.total_mismatches),
            ("PAM-proximal seed", self.seed_mismatches),
        )
        self.background_list = QListWidget()
        self.background_list.setMaximumHeight(70)
        screen.add_widget(self.background_list)
        buttons = QWidget()
        row = QHBoxLayout(buttons)
        row.setContentsMargins(0, 0, 0, 0)
        self.add_background_button = QPushButton("Add background from library…")
        self.add_background_button.clicked.connect(self._choose_background)
        self.clear_background_button = QPushButton("Clear")
        self.clear_background_button.clicked.connect(self._clear_backgrounds)
        row.addWidget(self.add_background_button)
        row.addWidget(self.clear_background_button)
        row.addStretch(1)
        screen.add_widget(buttons)
        self._fill_effectors()

    def _limit_seed(self, total: int) -> None:
        self.seed_mismatches.setMaximum(total)

    def _fill_effectors(self) -> None:
        self.effector_box.blockSignals(True)
        self.effector_box.clear()
        for rule in effector_rules(self.system_box.currentText()):
            self.effector_box.addItem(effector_label(rule), rule.rule_id)
        self.effector_box.blockSignals(False)
        self._on_effector()

    def rule(self):
        return get_effector_rule(self.effector_box.currentData())

    def _on_effector(self) -> None:
        if self.effector_box.count() == 0:
            return
        rule = self.rule()
        self.guide_length.blockSignals(True)
        self.guide_length.clear()
        for length in rule.guide_lengths:
            self.guide_length.addItem(str(length), length)
        index = self.guide_length.findData(rule.default_guide_length)
        self.guide_length.setCurrentIndex(max(0, index))
        self.guide_length.blockSignals(False)
        self.rule_note.setText(
            f"Effector {rule.effector} · PAM {rule.pam_iupac} ({rule.pam_side}) · seed "
            f"{rule.seed_length} nt {rule.seed_side} · {rule.pam_interpretation}"
        )
        self._update_ready()

    # -- the input ---------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, "Guide discovery runs on DNA.")
            return
        for box in (self.start, self.end):
            box.setMaximum(document.length)
        self.start.setValue(1)
        self.end.setValue(document.length)
        self._update_ready()

    def _update_ready(self) -> None:
        if self.document is None or self.document.molecule_type is not MoleculeType.DNA:
            return
        if self.minimum_gc.value() > self.maximum_gc.value():
            self.run_bar.set_ready(
                False, "Minimum GC threshold cannot exceed the maximum threshold."
            )
            return
        try:
            validate_target_region(self.document, self.start.value(), self.end.value())
        except ValueError as exc:
            self.run_bar.set_ready(False, str(exc))
            return
        self.run_bar.set_ready(True, "")

    def _choose_background(self) -> None:
        from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS, read_item
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            extensions=SEQUENCE_EXTENSIONS,
            title="Choose a background sequence",
            parent=self,
        )
        self._background_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            record = self.store.index.get(dialog.chosen_id)
            content = read_item(self.store.item_path(record.rel_path))
            if content.error or not content.documents:
                self.notice.fail(content.error or "That item holds no sequence record.")
                return
            self.backgrounds.extend(content.documents)
            self.background_list.addItem(f"{record.name} · {content.documents[0].length:,} bp")

        dialog.finished.connect(chosen)
        dialog.open()

    def _clear_backgrounds(self) -> None:
        self.backgrounds = []
        self.background_list.clear()

    # -- running -----------------------------------------------------------

    def read_settings(self) -> dict:
        return {
            "rule_id": self.rule().rule_id,
            "start_1b": self.start.value(),
            "end_1b": self.end.value(),
            "guide_length": self.guide_length.currentData(),
            "minimum_gc": self.minimum_gc.value(),
            "maximum_gc": self.maximum_gc.value(),
        }

    def running_text(self) -> str:
        return "Scanning both strands for strict native-PAM candidates…"

    def run(self, document, settings):
        with guarded_operation("crispr_discovery", document.length):
            return find_guides(document, **settings)

    # -- results -----------------------------------------------------------

    def show_results(self, envelope) -> None:
        # crispr_design states its own evidence and references on the
        # envelope; show them beside what the tool says about itself.
        self.set_method_sources(envelope)
        guides = envelope.results["guides"]
        rule = envelope.results["rule"]
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(
            [
                ("Candidates", f"{len(guides):,}"),
                ("Effector", rule["effector"]),
                ("PAM site", rule["pam_iupac"]),
                ("On-target score", "Not calculated"),
            ]
        )
        if not guides:
            self.notice.warn(
                "No strict native-PAM candidate lies fully inside the selected target region."
            )
            return

        self.guide_table = ResultTable()
        self.add_result_section("Candidate guides", self.guide_table, shown=True)
        self.guide_table.show_rows(guide_rows(envelope))
        caption = QLabel(
            "Ranking uses only the number of explicit warning flags and distance from 50% GC. It "
            "is not an experimental activity score."
        )
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        self.add_result_widget(caption)

        self._build_off_target_section(guides)
        self.add_save_button(
            "Save guide candidates as CSV to library",
            lambda: ToolOutput(
                data=guide_csv(self.result).encode("utf-8"),
                file_name=f"{self.document.name}_crispr_guides.csv",
                mime="text/csv",
            ),
        )

    def _build_off_target_section(self, guides: list[dict]) -> None:
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(8)
        note = QLabel(
            "Computational sequence matches do not guarantee cleavage, activity, specificity or "
            "safety. This local screen is not a clinical, regulatory or genome-wide validation "
            "method."
        )
        note.setObjectName("muted")
        note.setWordWrap(True)
        layout.addWidget(note)
        self.guide_choice = QListWidget()
        self.guide_choice.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        self.guide_choice.setMaximumHeight(110)
        for guide in guides:
            self.guide_choice.addItem(
                f"#{guide['rank']} · {guide['guide_dna']} · {guide['pam_sequence']} · "
                f"{guide['strand']} · {guide['target_coordinates_1b']}"
            )
        layout.addWidget(self.guide_choice)
        self.screen_button = QPushButton("Screen selected guides locally")
        self.screen_button.clicked.connect(self._run_off_targets)
        layout.addWidget(self.screen_button)
        self.off_target_note = QLabel(
            "Choose background sequences above and the guides to screen."
            if not self.backgrounds
            else ""
        )
        self.off_target_note.setObjectName("muted")
        self.off_target_note.setWordWrap(True)
        layout.addWidget(self.off_target_note)
        self.off_target_table = ResultTable(empty_text="No local off-target screen has been run.")
        layout.addWidget(self.off_target_table)
        self.add_result_section("Local off-target screen", body)

    def selected_guide_ids(self) -> list[str]:
        guides = self.result.results["guides"]
        return [
            guides[index.row()]["candidate_id"] for index in self.guide_choice.selectedIndexes()
        ]

    def _run_off_targets(self) -> None:
        guide_ids = self.selected_guide_ids()
        if not guide_ids or not self.backgrounds:
            self.off_target_note.setText(
                "Choose at least one guide and one background sequence first."
            )
            return
        total = self.document.length + sum(item.length for item in self.backgrounds)
        try:
            with guarded_operation("crispr_off_targets", total):
                analyze_crispr_off_targets(
                    self.result,
                    self.document,
                    self.backgrounds,
                    guide_ids=guide_ids,
                    maximum_total_mismatches=self.total_mismatches.value(),
                    maximum_seed_mismatches=self.seed_mismatches.value(),
                )
        except Exception as exc:  # noqa: BLE001 - the science's message is user-facing.
            self.off_target_note.setText(str(exc))
            return
        hits = list(self.result.results.get("off_targets") or [])
        self.off_target_table.show_rows(hits)
        self.off_target_note.setText(
            f"{len(hits)} match(es) within {self.total_mismatches.value()} mismatch(es) across "
            f"{len(self.backgrounds)} background sequence(s)."
        )
        if "Save off-target results as CSV to library" not in self._save_buttons:
            self.add_save_button(
                "Save off-target results as CSV to library",
                lambda: ToolOutput(
                    data=off_target_csv(self.result).encode("utf-8"),
                    file_name=f"{self.document.name}_crispr_offtargets.csv",
                    mime="text/csv",
                ),
            )
