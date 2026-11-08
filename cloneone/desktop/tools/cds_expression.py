"""CDS Expression Cloning as a native screen: the GOI Optimization stage.

The science is ``cloneone.services.expression`` and the expression modules it
builds on: the preflight checks, the architecture design, the codon
optimization, the protein assessment, the purification guidance and the ZIP
report. Nothing is recalculated here.

The later stages of the workflow — GOI cloning, Final Construct Validation,
Suggested Cloning Primers and AI Review — are added to this screen as they
are converted.
"""

from __future__ import annotations

import json

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QLabel,
    QLineEdit,
    QListWidget,
    QSpinBox,
    QTextEdit,
)

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.cds_cloning import CdsCloningPanel
from cloneone.desktop.tools.cds_primers import AiReviewPanel, SuggestedPrimersPanel
from cloneone.desktop.tools.construct_review import ConstructReviewPanel
from cloneone.desktop.tools.host_selector import HostSelector
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    Disclosure,
    MetricRow,
    NoticeBar,
    ResultTable,
    SequenceBox,
)
from cloneone.services.expression import (
    C_TAG_STOP_WARNING,
    CODON_STRATEGY_LABELS,
    DEFAULT_AVOID_SITES,
    FINAL_STOP_CHOICES,
    N_TAG_START_NOTE,
    OPTIMIZATION_METHOD_NOTE,
    POOR_FIT_NOTE,
    PROTEIN_CHANGED_ERROR,
    REPORT_NOTE,
    RNA_IN_CDS_WARNING,
    START_CODON_ACTIONS,
    STRONG_OPTIMIZATION_WARNING,
    ExpressionDesignRequest,
    buffer_guidance_rows,
    cds_is_usable,
    codon_strategy_for,
    expression_risk_rows,
    has_terminal_stop,
    optimization_metric_rows,
    protein_property_metrics,
    run_expression_design,
    start_codon_note,
)
from cloneone.services.expression_preflight import inspect_expression_input
from cloneone.services.rna_analysis import guardrail_document_from_record, lightweight_rna_detection
from expression_architecture import (
    COMPONENT_LIBRARY,
    DONOR_GROUPS,
    component_options_for_host,
    donor_expression_transition,
)
from expression_report import build_expression_package
from expression_tools import RESTRICTION_SITES
from expression_visualization import full_design_change_table_rows

METHOD = (
    "<b>Optimization method and limitations</b><br>"
    f"&bull; {OPTIMIZATION_METHOD_NOTE}<br>"
    f"&bull; {POOR_FIT_NOTE}"
)
NOT_DNA = "GOI Optimization runs on a DNA coding sequence."
NOT_A_CDS = "Open an A/C/G/T coding sequence whose length is divisible by 3."
NO_NAME = "Enter the GOI / gene name before running expression design."
UNRESOLVED_HOST = "Resolve the expression host before running expression design."
OPEN_RNA_TOOL = "Open RNA Expression Cloning"


class CdsExpressionScreen(ToolScreen):
    route = "cds-expression-cloning"
    title = "CDS Expression Cloning"
    description = (
        "Design and codon-optimize a coding sequence for an expression host, with explicit "
        "start/stop handling, N- and C-terminal components and sites to avoid."
    )
    run_label = "OPTIMIZE GOI"
    method_text = METHOD
    input_title = "1  Gene of interest"

    def __init__(self, store, item_id=None, parent=None):
        self.source_record: dict | None = None
        self.rna_guard: dict | None = None
        self.guardrail_note = ""
        self.preflight: dict | None = None
        self.construct = None
        self.review_panel = None
        self.cloning_panel = None
        self.primers_panel = None
        self.ai_panel = None
        self.preferred_method = ""
        super().__init__(store, item_id=item_id, parent=parent)

    def set_cloning_method(self, method: str) -> None:
        """Open the cloning stage on this strategy, now or when it appears."""

        self.preferred_method = str(method or "")
        panel = self.cloning_panel
        if panel is not None:
            index = panel.method_box.findData(self.preferred_method)
            if index >= 0:
                panel.method_box.setCurrentIndex(index)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        self._build_host_group()
        self._build_codon_group()
        self._build_component_group()
        self._describe_transition()
        self._follow_sequence()

    def _build_host_group(self) -> None:
        group = self.add_settings_group("2  Hosts, start and stop")
        self.goi_name_field = QLineEdit()
        self.goi_name_field.setPlaceholderText("e.g. fimH")
        self.goi_name_field.textChanged.connect(lambda _text: self._refresh_ready())
        group.add_row("GOI / gene name", self.goi_name_field)

        self.donor_box = QComboBox()
        for donor in DONOR_GROUPS:
            self.donor_box.addItem(donor, donor)
        self.donor_box.currentIndexChanged.connect(lambda _index: self._describe_transition())
        group.add_row("GOI donor host", self.donor_box)
        self.host_selector = HostSelector()
        self.host_selector.hostChanged.connect(self._on_host_changed)
        group.add_widget(self.host_selector)
        self.transition_label = QLabel("")
        self.transition_label.setObjectName("muted")
        self.transition_label.setWordWrap(True)
        group.add_widget(self.transition_label)

        self.start_box = QComboBox()
        for action in START_CODON_ACTIONS:
            self.start_box.addItem(action, action)
        group.add_row("Start-codon action", self.start_box)
        self.remove_stop_check = QCheckBox("Remove terminal stop codon")
        self.remove_stop_check.setToolTip(
            "Use this when translation must continue into a C-terminal tag/fusion."
        )
        self.remove_stop_check.toggled.connect(lambda _on: self._refresh_ready())
        group.add_widget(self.remove_stop_check)
        self.start_note = QLabel("")
        self.start_note.setObjectName("muted")
        self.start_note.setWordWrap(True)
        group.add_widget(self.start_note)

    def _build_codon_group(self) -> None:
        group = self.add_settings_group("3  Codon optimization")
        self.five_prime_check = QCheckBox("Adapt the early coding region for the expression host")
        self.five_prime_check.setToolTip(
            "Optional synonymous early-CDS design. It does not add a signal peptide or validate "
            "a secretion leader."
        )
        group.add_widget(self.five_prime_check)
        self.strategy_box = QComboBox()
        for label in CODON_STRATEGY_LABELS:
            self.strategy_box.addItem(label, label)
        self.strategy_box.setCurrentIndex(CODON_STRATEGY_LABELS.index("Balanced optimization"))
        self.strategy_box.currentIndexChanged.connect(lambda _index: self._follow_strategy())
        group.add_row("Codon strategy", self.strategy_box)
        self.strategy_notice = NoticeBar()
        group.add_widget(self.strategy_notice)

        self.gc_low = QSpinBox()
        self.gc_low.setRange(20, 80)
        self.gc_low.setValue(40)
        self.gc_high = QSpinBox()
        self.gc_high.setRange(20, 80)
        self.gc_high.setValue(65)
        group.add_row("Target GC minimum (%)", self.gc_low)
        group.add_row("Target GC maximum (%)", self.gc_high)

        self.avoid_list = QListWidget()
        self.avoid_list.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        self.avoid_list.setMaximumHeight(96)
        for name in RESTRICTION_SITES:
            self.avoid_list.addItem(name)
        for row in range(self.avoid_list.count()):
            if self.avoid_list.item(row).text() in DEFAULT_AVOID_SITES:
                self.avoid_list.item(row).setSelected(True)
        group.add_row("Restriction sites to avoid", self.avoid_list)
        note = QLabel(POOR_FIT_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        group.add_widget(note)

        self.frequency_section = Disclosure("Documented codon-frequency table (optional)")
        group.add_widget(self.frequency_section)
        self.frequency_text = QTextEdit()
        self.frequency_text.setAcceptRichText(False)
        self.frequency_text.setFixedHeight(80)
        self.frequency_text.setPlaceholderText(
            "Host codon-frequency JSON: host, source, release, genetic_code and all sense-codon "
            "frequencies. The host must match the selected recipient exactly."
        )
        self.frequency_section.add_widget(self.frequency_text)
        self._follow_strategy()

    def _build_component_group(self) -> None:
        group = self.add_settings_group("4  Tags and fusion components")
        self.n_list = QListWidget()
        self.n_list.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        self.n_list.setMaximumHeight(96)
        self.n_list.itemSelectionChanged.connect(self._follow_components)
        group.add_row("N-terminal", self.n_list)
        self.c_list = QListWidget()
        self.c_list.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        self.c_list.setMaximumHeight(96)
        self.c_list.itemSelectionChanged.connect(self._follow_components)
        group.add_row("C-terminal", self.c_list)
        self.component_notice = NoticeBar()
        group.add_widget(self.component_notice)

        self.component_section = Disclosure("Optional component sequence details")
        group.add_widget(self.component_section)
        self.component_fields: dict[str, tuple[QLineEdit, QTextEdit]] = {}

        self.final_stop_box = QComboBox()
        for choice in FINAL_STOP_CHOICES:
            self.final_stop_box.addItem(choice, choice)
        group.add_row("Stop codon at the end of the final construct", self.final_stop_box)
        self.component_group = group
        self._fill_component_lists()

    # -- the settings react ------------------------------------------------

    def _on_host_changed(self) -> None:
        self._describe_transition()
        self._fill_component_lists()
        self._refresh_ready()

    def _describe_transition(self) -> None:
        recipient = self.host_selector.recipient()
        transition = donor_expression_transition(self.donor_group(), recipient["name"], recipient)
        self.transition_label.setText(str(transition.get("explanation") or ""))

    def _fill_component_lists(self) -> None:
        recipient = self.host_selector.recipient()
        host = recipient["name"]
        for widget, terminus in ((self.n_list, "N"), (self.c_list, "C")):
            kept = {item.text() for item in widget.selectedItems()}
            widget.blockSignals(True)
            widget.clear()
            for name in component_options_for_host(host, terminus, recipient):
                widget.addItem(name)
            for row in range(widget.count()):
                if widget.item(row).text() in kept:
                    widget.item(row).setSelected(True)
            widget.blockSignals(False)
        self._follow_components()

    def _follow_components(self) -> None:
        """Show a sequence box for each chosen component that needs one."""

        chosen = list(dict.fromkeys(self.n_components() + self.c_components()))
        for name in chosen:
            meta = COMPONENT_LIBRARY[name]
            if not meta.get("requires_user_sequence") or name in self.component_fields:
                continue
            protein_field = QLineEdit()
            protein_field.setPlaceholderText(f"{name}: verified protein sequence")
            dna_field = QTextEdit()
            dna_field.setAcceptRichText(False)
            dna_field.setFixedHeight(56)
            dna_field.setPlaceholderText(f"{name}: verified DNA sequence")
            caption = QLabel(f"{name} — {meta.get('source_note', '')}")
            caption.setObjectName("muted")
            caption.setWordWrap(True)
            self.component_section.add_widget(caption)
            self.component_section.add_widget(protein_field)
            self.component_section.add_widget(dna_field)
            self.component_fields[name] = (protein_field, dna_field)
        self.component_section.setVisible(bool(self.component_fields))
        self.component_notice.clear()
        messages = []
        if self.n_components():
            messages.append(N_TAG_START_NOTE)
        if (
            self.c_components()
            and has_terminal_stop(self.sequence())
            and not self.remove_stop_check.isChecked()
        ):
            messages.append(C_TAG_STOP_WARNING)
        if messages:
            self.component_notice.warn("\n".join(messages))
        self._refresh_ready()

    def _follow_strategy(self) -> None:
        self.strategy_notice.clear()
        if self.strategy_box.currentData() == "Strong optimization":
            self.strategy_notice.warn(STRONG_OPTIMIZATION_WARNING)

    # -- what the settings say ---------------------------------------------

    def donor_group(self) -> str:
        return str(self.donor_box.currentData())

    def sequence(self) -> str:
        return self.document.sequence if self.document else ""

    def goi_name(self) -> str:
        return self.goi_name_field.text().strip()

    def n_components(self) -> list[str]:
        return [item.text() for item in self.n_list.selectedItems()]

    def c_components(self) -> list[str]:
        return [item.text() for item in self.c_list.selectedItems()]

    def avoid_sites(self) -> list[str]:
        return [item.text() for item in self.avoid_list.selectedItems()]

    def codon_frequencies(self) -> dict | None:
        text = self.frequency_text.toPlainText().strip()
        return json.loads(text) if text else None

    def _component_specs(self, names: list[str]) -> list[dict]:
        specs = []
        for name in names:
            protein_field, dna_field = self.component_fields.get(name, (None, None))
            specs.append(
                {
                    "name": name,
                    "protein_seq": protein_field.text().strip() if protein_field else "",
                    "dna_seq": dna_field.toPlainText().strip() if dna_field else "",
                }
            )
        return specs

    # -- the opened sequence -----------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, NOT_DNA)
            return
        from final_review_tools import suggested_gene_name

        self.source_record = {
            "name": document.name,
            "sequence": document.sequence,
            "features": list(document.features),
            "topology": document.topology,
            "format": document.source.format,
            "source_filename": document.source.filename or "",
            "annotations": dict(document.annotations),
        }
        self.goi_name_field.setText(suggested_gene_name(self.source_record) or document.name)
        self._follow_sequence()

    def _follow_sequence(self) -> None:
        """Read the opened CDS: its start, its stop, whether it is RNA, and the preflight."""

        sequence = self.sequence()
        self.start_note.setText(start_codon_note(sequence) if sequence else "")
        self.remove_stop_check.setEnabled(has_terminal_stop(sequence))
        self.rna_guard = None
        self.preflight = None
        if not sequence:
            return
        # The helper returns (document, note): the note names any record detail
        # that could not be carried over, which the person must be told about.
        document, note = guardrail_document_from_record(sequence, self.source_record)
        self.guardrail_note = note
        self.rna_guard = lightweight_rna_detection(document) if document else None
        self._follow_components()

    def is_rna_like(self) -> bool:
        return bool(self.rna_guard and self.rna_guard.get("is_rna_like"))

    def run_preflight(self) -> dict | None:
        """The checks the web page runs before it offers to optimize."""

        recipient = self.host_selector.recipient()
        if not self.sequence() or recipient.get("status") != "resolved":
            return None
        self.preflight = inspect_expression_input(
            self.sequence(),
            donor_group=self.donor_group(),
            recipient=recipient,
            source_record=self.source_record,
        )
        return self.preflight

    def blockers(self) -> list[str]:
        """Everything that stops this GOI from being optimized."""

        reasons: list[str] = []
        if self.document is None or self.document.molecule_type is not MoleculeType.DNA:
            return [NOT_DNA]
        structural_rna = bool(self.rna_guard and self.rna_guard.get("structural_rna_likely"))
        if not cds_is_usable(self.sequence()) or structural_rna:
            reasons.append(NOT_A_CDS)
        if not self.goi_name():
            reasons.append(NO_NAME)
        if self.host_selector.recipient().get("status") != "resolved":
            reasons.append(UNRESOLVED_HOST)
        if (
            self.c_components()
            and has_terminal_stop(self.sequence())
            and not self.remove_stop_check.isChecked()
        ):
            reasons.append(C_TAG_STOP_WARNING)
        preflight = self.run_preflight()
        if preflight:
            reasons.extend(preflight["blockers"])
        return reasons

    def _refresh_ready(self) -> None:
        if self.document is None:
            return
        reasons = self.blockers()
        self.run_bar.set_ready(not reasons, reasons[0] if reasons else "")
        self.notice.clear()
        if self.guardrail_note:
            self.notice.warn(self.guardrail_note)
        if self.is_rna_like():
            self.notice.warn(
                RNA_IN_CDS_WARNING
                + f"\nRNA evidence: {self.rna_guard.get('rna_class') or 'RNA'} — "
                + f"{self.rna_guard.get('subtype') or 'unresolved'} · "
                + f"{self.rna_guard.get('confidence')}"
            )

    # -- optimizing --------------------------------------------------------

    def read_settings(self) -> ExpressionDesignRequest:
        recipient = self.host_selector.recipient()
        return ExpressionDesignRequest(
            target_cds=self.sequence(),
            donor_group=self.donor_group(),
            expression_host=recipient["name"],
            host_profile=str(recipient.get("profile", "")),
            recipient=recipient,
            source_record=self.source_record,
            codon_frequencies=self.codon_frequencies(),
            five_prime_enabled=self.five_prime_check.isChecked(),
            codon_strategy=codon_strategy_for(str(self.strategy_box.currentData())),
            n_components=self._component_specs(self.n_components()),
            c_components=self._component_specs(self.c_components()),
            start_codon_action=(
                "Use ATG" if self.start_box.currentData() == "ATG as start" else "Keep original"
            ),
            native_stop_action=(
                "Remove native stop" if self.remove_stop_check.isChecked() else "Keep native stop"
            ),
            final_stop_codon=str(self.final_stop_box.currentData()),
            target_gc=(self.gc_low.value(), self.gc_high.value()),
            avoid_sites=self.avoid_sites(),
        )

    def running_text(self) -> str:
        return "Designing and optimizing the coding sequence…"

    def run(self, document, settings):
        return run_expression_design(settings)

    # -- the optimized GOI -------------------------------------------------

    def show_results(self, result) -> None:
        self.construct = None
        self.review_panel = None
        self.primers_panel = None
        self.ai_panel = None
        design = result.design
        optimization = result.optimization
        assessment = result.assessment
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(protein_property_metrics(assessment))
        for warning in list(design.warnings) + list(optimization.warnings or []):
            self.notice.warn(warning)
        if not optimization.protein_unchanged:
            self.notice.fail(PROTEIN_CHANGED_ERROR)

        self.optimized_box = SequenceBox()
        self.add_result_section("Final coding sequence", self.optimized_box, shown=True)
        self.optimized_box.set_sequence(optimization.optimized)

        self.risk_table = ResultTable(empty_text="No expression risk was reported.")
        self.add_result_section("Protein expression profile", self.risk_table)
        self.risk_table.show_rows(expression_risk_rows(assessment))
        self.recipient_notes = QLabel(
            "\n".join(
                f"• {row['Finding']} {row['Action']}"
                for row in assessment.get("recipient_analysis", [])
            )
        )
        self.recipient_notes.setWordWrap(True)
        self.recipient_notes.setObjectName("muted")
        self.add_result_section("Recipient analysis", self.recipient_notes)

        self.buffer_table = ResultTable(
            empty_text="No buffer guidance available for this sequence."
        )
        self.add_result_section("Purification guide", self.buffer_table)
        self.buffer_table.show_rows(buffer_guidance_rows(result.buffer_guidance))

        self.changes_table = ResultTable(empty_text="No sequence modification was recorded.")
        self.add_result_section("Modification log", self.changes_table)
        self.change_rows = full_design_change_table_rows(
            design.design_changes, optimization.changes
        )
        self.changes_table.show_rows(self.change_rows)

        self.optimization_table = ResultTable()
        self.add_result_section("Optimization details", self.optimization_table)
        self.optimization_table.show_rows(optimization_metric_rows(design, optimization))

        self._build_saves(result)
        self._build_cloning(result)
        self.method_box.setText(METHOD + f"<br><br>{REPORT_NOTE}")

    def _build_cloning(self, result) -> None:
        """Stage 2: the optimized GOI goes straight into the cloning stage."""

        self.cloning_panel = CdsCloningPanel(self.store)
        self.cloning_panel.saveRequested.connect(
            lambda output: self.resultProduced.emit(output, self.input_ids())
        )
        self.cloning_panel.constructReady.connect(self._on_construct)
        self.add_result_widget(self.cloning_panel)
        self.cloning_panel.set_optimized_goi(
            result.optimization.optimized, self.goi_name() or "goi"
        )
        if self.preferred_method:
            self.set_cloning_method(self.preferred_method)

    def _on_construct(self, construct) -> None:
        """Stage 3: the cloned construct opens in Final Construct Validation."""

        self.construct = construct
        if self.review_panel is None:
            self.review_panel = ConstructReviewPanel(rna=False)
            self.review_panel.saveRequested.connect(
                lambda output: self.resultProduced.emit(output, self.input_ids())
            )
            self.add_result_section("Final Construct Validation", self.review_panel, shown=True)
        self.review_panel.load(
            construct, circular=(construct.metadata or {}).get("topology") == "circular"
        )
        self._build_last_stages(construct)

    def _build_last_stages(self, construct) -> None:
        """Stages four and five: suggested primers, then the optional AI review."""

        if self.primers_panel is None:
            self.primers_panel = SuggestedPrimersPanel()
            self.primers_panel.saveRequested.connect(
                lambda output: self.resultProduced.emit(output, self.input_ids())
            )
            self.add_result_section("Suggested Cloning Primers", self.primers_panel, shown=False)
            self.ai_panel = AiReviewPanel()
            self.ai_panel.saveRequested.connect(
                lambda output: self.resultProduced.emit(output, self.input_ids())
            )
            self.add_result_section("AI Review", self.ai_panel, shown=False)
        self.primers_panel.load(
            construct,
            name=str((construct.metadata or {}).get("goi_name") or self.goi_name()),
            topology=str((construct.metadata or {}).get("topology") or "circular"),
            cloning_method=self.cloning_panel.method(),
            rows=self.cloning_panel.primer_rows,
        )

    def _build_saves(self, result) -> None:
        name = self.goi_name() or "goi"
        self.add_save_button(
            "Save optimized GOI as FASTA to library",
            lambda: ToolOutput(
                data=f">{name}_optimized_goi\n{result.optimization.optimized}\n".encode(),
                file_name=f"{name}_optimize_goi.fasta",
                mime="text/plain",
            ),
        )
        self.add_save_button(
            "Save GOI expression report (.zip) to library",
            lambda: ToolOutput(
                data=build_expression_package(
                    "CloneOne for Mac",
                    self.sequence(),
                    self.host_selector.recipient()["name"],
                    result.design,
                    result.optimization,
                    result.assessment,
                    list(result.buffer_guidance or []),
                    self.change_rows,
                ),
                file_name=f"{name}_expression_report.zip",
                mime="application/zip",
            ),
        )
