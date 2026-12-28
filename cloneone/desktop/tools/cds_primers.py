"""The last two stages of CDS Expression Cloning, natively.

Suggested Cloning Primers designs on the validated construct through
``cloneone.services.primer_design`` and offers the same ten files the web page
offers. AI Review builds a request preview through ``cloneone.ai`` and sends
nothing: CloneOne contacts no provider in this release.
"""

from __future__ import annotations

import json

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QLabel,
    QListWidget,
    QPushButton,
    QSpinBox,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from cloneone.ai import (
    BIOLOGICAL_MODELS,
    GENERAL_REVIEWERS,
    ReviewRequestError,
    build_review_request,
)
from cloneone.ai.registry import labels as ai_option_labels
from cloneone.ai.requests import DATA_LEVELS, REVIEW_TASKS
from cloneone.desktop.tools.screen import ToolOutput
from cloneone.desktop.tools.widgets import (
    FormGroup,
    MetricRow,
    MissingExtra,
    NoticeBar,
    ResultTable,
    SequenceBox,
    SvgFigure,
)
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.sequence_utils import make_genbank
from cloneone.legacy.visualization import plasmid_raster, plasmid_svg
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.primer3_runtime import (
    has_primer3,
    install_command,
    missing_message,
)
from cloneone.services.primer_design import (
    PRIMER_PURPOSES,
    PRIMER_STAGE_NOTE,
    TRANSFERRED_PRIMER_NOTE,
    amplicon_fasta,
    build_primer_workbook,
    construct_document,
    default_primer_target,
    design_primers_for_purpose,
    envelope_json,
    primer_csv,
    primer_fasta,
    primer_report_markdown,
    primer_rows,
    safe_primer_name,
    validate_target_region,
)

AI_NOTICE = (
    "AI Review is an optional, user-initiated advisory layer. CloneOne never selects a provider, "
    "model, task or data-sharing level automatically. This release creates a request preview only "
    "and does not contact an external service."
)
AI_NOT_SENT = (
    "This preview has not been sent. AI output must not overwrite deterministic CloneOne results "
    "or be presented as experimental validation."
)
AI_METHOD = (
    "AI Review creates a user-controlled request preview only. It does not contact an external "
    "provider in this release, and any future model output must remain separate from "
    "deterministic results."
)
MODEL_ID_NOTE = "Enter a model identifier only for each general reviewer you select."
CONSENT_TEXT = (
    "I reviewed these choices and understand that a future connected provider may receive the "
    "selected data."
)


class SuggestedPrimersPanel(QWidget):
    """Design and export primers for a validated final construct."""

    saveRequested = Signal(object)

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.construct = None
        self.document = None
        self.envelope = None
        self.cloning_method = ""
        self.transferred_rows: list[dict] = []

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(12)
        self._build_settings(layout)
        self._build_results(layout)
        self._follow_purpose()

    # -- the construct -----------------------------------------------------

    def load(self, construct, *, name: str, topology: str, cloning_method: str, rows=()) -> None:
        """Take the validated construct and whatever primers came with it."""

        self.construct = construct
        self.cloning_method = str(cloning_method or "")
        self.transferred_rows = [dict(row) for row in rows]
        self.document = construct_document(
            construct,
            name=name or "Final cloned construct",
            topology=topology,
            cloning_method=self.cloning_method,
        )
        self.metrics.show_metrics(
            [
                ("Name", self.document.name),
                ("Length", f"{self.document.length:,} bp"),
                ("Topology", self.document.topology.title()),
                ("Annotations", str(len(self.document.features))),
            ]
        )
        self.source_label.setText(
            f"Source: {self.document.source.method} · Cloning workflow: "
            f"{self.cloning_method or 'not recorded'} · {PRIMER_STAGE_NOTE}"
        )
        self.construct_box.set_sequence(self.document.sequence)
        self.transferred_table.show_rows(self.transferred_rows)
        self.transferred_table.setVisible(bool(self.transferred_rows))
        self.transferred_note.setVisible(bool(self.transferred_rows))
        start, end = default_primer_target(construct, self.document.length)
        for spin, value in ((self.start_spin, start), (self.end_spin, end)):
            spin.setRange(1, self.document.length)
            spin.setValue(min(value, self.document.length))
        self._clear_results()
        self._check()

    # -- the design settings -----------------------------------------------

    def _build_settings(self, layout) -> None:
        group = FormGroup("Suggested Cloning Primers")
        layout.addWidget(group)
        self.metrics = MetricRow()
        group.add_widget(self.metrics)
        self.source_label = QLabel("")
        self.source_label.setObjectName("muted")
        self.source_label.setWordWrap(True)
        group.add_widget(self.source_label)
        self.construct_box = SequenceBox()
        group.add_widget(self.construct_box)
        self.transferred_note = QLabel(TRANSFERRED_PRIMER_NOTE)
        self.transferred_note.setObjectName("muted")
        self.transferred_note.setWordWrap(True)
        self.transferred_table = ResultTable()
        group.add_widget(self.transferred_table)
        group.add_widget(self.transferred_note)
        self.transferred_table.hide()
        self.transferred_note.hide()

        self.start_spin = QSpinBox()
        self.start_spin.setRange(1, 1)
        self.start_spin.valueChanged.connect(lambda _value: self._check())
        group.add_row("Target start (1-based)", self.start_spin)
        self.end_spin = QSpinBox()
        self.end_spin.setRange(1, 1)
        self.end_spin.valueChanged.connect(lambda _value: self._check())
        group.add_row("Target end (inclusive)", self.end_spin)

        self.purpose_box = QComboBox()
        for purpose in PRIMER_PURPOSES:
            self.purpose_box.addItem(purpose, purpose)
        self.purpose_box.currentIndexChanged.connect(lambda _index: self._follow_purpose())
        group.add_row("Primer purpose", self.purpose_box)

        self.tm_spin = QDoubleSpinBox()
        self.tm_spin.setRange(50.0, 70.0)
        self.tm_spin.setSingleStep(0.5)
        self.tm_spin.setValue(60.0)
        self.tm_row = group.add_row("Target annealing Tm (°C)", self.tm_spin)
        self.tm_label = group.label_for(self.tm_spin)
        self.upstream_spin = QSpinBox()
        self.upstream_spin.setRange(0, 2000)
        self.upstream_spin.setSingleStep(50)
        self.upstream_spin.setValue(200)
        self.upstream_row = group.add_row("Upstream context (bp)", self.upstream_spin)
        self.upstream_label = group.label_for(self.upstream_spin)
        self.downstream_spin = QSpinBox()
        self.downstream_spin.setRange(0, 2000)
        self.downstream_spin.setSingleStep(50)
        self.downstream_spin.setValue(200)
        self.downstream_row = group.add_row("Downstream context (bp)", self.downstream_spin)
        self.downstream_label = group.label_for(self.downstream_spin)

        names = sorted(ENZYMES)
        self.forward_enzyme = QComboBox()
        self.reverse_enzyme = QComboBox()
        for box, default in ((self.forward_enzyme, "EcoRI"), (self.reverse_enzyme, "XhoI")):
            for name in names:
                box.addItem(name, name)
            if default in names:
                box.setCurrentIndex(names.index(default))
        self.forward_row = group.add_row("Forward restriction enzyme", self.forward_enzyme)
        self.forward_label = group.label_for(self.forward_enzyme)
        self.reverse_row = group.add_row("Reverse restriction enzyme", self.reverse_enzyme)
        self.reverse_label = group.label_for(self.reverse_enzyme)

        self.notice = NoticeBar()
        group.add_widget(self.notice)
        self.design_button = QPushButton("Design suggested primers")
        self.design_button.setObjectName("primary")
        self.design_button.clicked.connect(self._design)
        group.add_widget(self.design_button)
        if not has_primer3():
            group.add_widget(MissingExtra(missing_message(), install_command()))
        self.settings_group = group

    def purpose(self) -> str:
        return str(self.purpose_box.currentData())

    def _follow_purpose(self) -> None:
        purpose = self.purpose()
        detection = purpose == "Detection primers"
        sanger = purpose == "Sanger sequencing primers"
        cloning = purpose == "Restriction cloning primers"
        for widget in (self.tm_row, self.tm_label):
            widget.setVisible(detection or cloning)
        for widget in (
            self.upstream_row,
            self.upstream_label,
            self.downstream_row,
            self.downstream_label,
        ):
            widget.setVisible(sanger)
        for widget in (
            self.forward_row,
            self.forward_label,
            self.reverse_row,
            self.reverse_label,
        ):
            widget.setVisible(cloning)
        self._check()

    def settings(self) -> dict:
        purpose = self.purpose()
        if purpose == "Detection primers":
            return {"target_tm": float(self.tm_spin.value())}
        if purpose == "Sanger sequencing primers":
            return {
                "upstream_context": self.upstream_spin.value(),
                "downstream_context": self.downstream_spin.value(),
            }
        return {
            "forward_enzyme": str(self.forward_enzyme.currentData()),
            "reverse_enzyme": str(self.reverse_enzyme.currentData()),
            "target_tm": float(self.tm_spin.value()),
        }

    def region(self):
        if self.document is None:
            return None
        return validate_target_region(self.document, self.start_spin.value(), self.end_spin.value())

    def _check(self) -> None:
        self.notice.clear()
        if not has_primer3():
            self.notice.warn(missing_message())
            self.design_button.setEnabled(False)
            return
        if self.document is None:
            self.design_button.setEnabled(False)
            return
        try:
            self.region()
        except ValueError as exc:
            self.notice.fail(str(exc))
            self.design_button.setEnabled(False)
            return
        self.design_button.setEnabled(True)

    # -- designing ---------------------------------------------------------

    def _build_results(self, layout) -> None:
        self.results_area = QWidget()
        self._results_layout = QVBoxLayout(self.results_area)
        self._results_layout.setContentsMargins(0, 0, 0, 0)
        self._results_layout.setSpacing(12)
        layout.addWidget(self.results_area)

    def _clear_results(self) -> None:
        self.envelope = None
        while self._results_layout.count():
            item = self._results_layout.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()

    def _design(self) -> None:
        self._clear_results()
        try:
            region = self.region()
            self.envelope = design_primers_for_purpose(
                self.document, region, self.purpose(), self.settings()
            )
        except Exception as exc:  # noqa: BLE001 - the science's own message is shown.
            self.notice.fail(str(exc))
            return
        self._show_results()

    def _show_results(self) -> None:
        envelope = self.envelope
        group = FormGroup("Designed primers")
        self._results_layout.addWidget(group)
        notice = NoticeBar()
        group.add_widget(notice)
        if envelope.warnings:
            notice.warn("\n".join(envelope.warnings))
        self.primer_table = ResultTable(empty_text="No primer was designed.")
        group.add_widget(self.primer_table)
        self.primer_table.show_rows(primer_rows(envelope, self.document))
        specificity = envelope.results.get("specificity") or {}
        if specificity:
            self.specificity_table = ResultTable()
            group.add_widget(self.specificity_table)
            self.specificity_table.show_rows(list(specificity.get("binding_sites") or []))

        self.map_figure = SvgFigure()
        group.add_widget(self.map_figure)
        self.map_figure.show_svg(self._map_svg())
        self._build_exports(group)

    def _map_svg(self) -> str:
        return plasmid_svg(
            self.document.length,
            features=self.document.features,
            title=self.document.name,
            size=620,
            width=760,
            height=620,
        )

    def exports(self) -> list[tuple[str, object, str, str]]:
        """The ten files this stage offers, exactly as the web page lists them."""

        envelope = self.envelope
        document = self.document
        stem = safe_primer_name(document.name)
        construct_fasta = (
            f">{stem} topology={document.topology} length={document.length}\n{document.sequence}\n"
        )
        return [
            (
                "primer table as CSV",
                primer_csv(envelope, document),
                f"{stem}_primers.csv",
                "text/csv",
            ),
            ("primers as FASTA", primer_fasta(envelope), f"{stem}_primers.fasta", "text/plain"),
            (
                "amplicons as FASTA",
                amplicon_fasta(envelope),
                f"{stem}_amplicons.fasta",
                "text/plain",
            ),
            ("final construct as FASTA", construct_fasta, f"{stem}.fasta", "text/plain"),
            (
                "annotated construct as GenBank",
                make_genbank(document.sequence, stem, document.topology, document.features),
                f"{stem}.gb",
                "text/plain",
            ),
            (
                "design audit as JSON",
                envelope_json(envelope),
                f"{stem}_primer_design.json",
                "application/json",
            ),
            (
                "primer design workbook as XLSX",
                build_primer_workbook(envelope, document),
                f"{stem}_primer_design.xlsx",
                "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            ),
            ("map as SVG", self._map_svg(), f"{stem}_map.svg", "image/svg+xml"),
            (
                "map as PNG",
                plasmid_raster(
                    document.length,
                    features=document.features,
                    title=document.name,
                    width=760,
                    height=620,
                    dpi=300,
                    fmt="PNG",
                ),
                f"{stem}_map.png",
                "image/png",
            ),
            (
                "full report as Markdown",
                primer_report_markdown(envelope, document, cloning_method=self.cloning_method),
                f"{stem}_primer_report.md",
                "text/markdown",
            ),
        ]

    def _build_exports(self, group: FormGroup) -> None:
        self.export_buttons: dict[str, QPushButton] = {}
        for label, data, filename, mime in self.exports():
            button = QPushButton(f"Save {label} to library")
            button.clicked.connect(
                lambda _checked=False, payload=data, name=filename, kind=mime: (
                    self.saveRequested.emit(
                        ToolOutput(
                            data=payload if isinstance(payload, bytes) else payload.encode("utf-8"),
                            file_name=name,
                            mime=kind,
                        )
                    )
                )
            )
            group.add_widget(button)
            self.export_buttons[label] = button


class AiReviewPanel(QWidget):
    """Prepare an AI review request. Nothing is sent."""

    saveRequested = Signal(object)

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.preview: dict | None = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(12)
        group = FormGroup("AI Review")
        layout.addWidget(group)
        notice = NoticeBar()
        group.add_widget(notice)
        notice.inform(AI_NOTICE)

        self.task_list = self._multi_list(REVIEW_TASKS)
        group.add_row("Review tasks", self.task_list)
        self.biological_list = self._multi_list(ai_option_labels(BIOLOGICAL_MODELS))
        group.add_row("Biological AI models", self.biological_list)
        self.reviewer_list = self._multi_list(ai_option_labels(GENERAL_REVIEWERS))
        group.add_row("General AI reviewers", self.reviewer_list)
        note = QLabel(MODEL_ID_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        group.add_widget(note)

        from PySide6.QtWidgets import QLineEdit

        self.model_fields: dict[str, QLineEdit] = {}
        for provider in ("OpenAI", "Claude", "DeepSeek"):
            field = QLineEdit()
            field.setPlaceholderText("Enter the exact provider model identifier")
            group.add_row(f"{provider} model identifier", field)
            self.model_fields[provider] = field

        self.level_box = QComboBox()
        self.level_box.addItem("Select what may be included", None)
        for level in DATA_LEVELS:
            self.level_box.addItem(level, level)
        group.add_row("Data-sharing level", self.level_box)

        self.content_box = QTextEdit()
        self.content_box.setAcceptRichText(False)
        self.content_box.setFixedHeight(140)
        self.content_box.setPlaceholderText(
            "Paste only the information you intend to include in the preview."
        )
        group.add_row("Sequence, calculated result or review context", self.content_box)
        self.consent_check = QCheckBox(CONSENT_TEXT)
        group.add_widget(self.consent_check)

        self.preview_button = QPushButton("Create request preview")
        self.preview_button.setObjectName("primary")
        self.preview_button.clicked.connect(self._create_preview)
        group.add_widget(self.preview_button)
        self.preview_notice = NoticeBar()
        group.add_widget(self.preview_notice)
        self.preview_box = QTextEdit()
        self.preview_box.setReadOnly(True)
        self.preview_box.setFixedHeight(180)
        self.preview_box.hide()
        group.add_widget(self.preview_box)
        self.save_button = QPushButton("Save request preview as JSON to library")
        self.save_button.clicked.connect(self._save_preview)
        self.save_button.hide()
        group.add_widget(self.save_button)
        method = QLabel(AI_METHOD)
        method.setObjectName("muted")
        method.setWordWrap(True)
        group.add_widget(method)
        self.group = group

    @staticmethod
    def _multi_list(options) -> QListWidget:
        widget = QListWidget()
        widget.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        widget.setMaximumHeight(96)
        for option in options:
            widget.addItem(str(option))
        return widget

    def set_content(self, text: str) -> None:
        self.content_box.setPlainText(str(text or ""))

    @staticmethod
    def _chosen(widget: QListWidget) -> list[str]:
        return [item.text() for item in widget.selectedItems()]

    def _create_preview(self) -> None:
        self.preview_notice.clear()
        try:
            self.preview = build_review_request(
                tasks=self._chosen(self.task_list),
                biological_models=self._chosen(self.biological_list),
                general_reviewers=self._chosen(self.reviewer_list),
                reviewer_model_ids={
                    provider: field.text().strip() for provider, field in self.model_fields.items()
                },
                data_level=self.level_box.currentData(),
                content=self.content_box.toPlainText(),
                consent=self.consent_check.isChecked(),
            )
        except ReviewRequestError as exc:
            self.preview = None
            self.preview_box.hide()
            self.save_button.hide()
            self.preview_notice.fail(str(exc))
            return
        self.preview_box.setPlainText(json.dumps(self.preview, indent=2))
        self.preview_box.show()
        self.save_button.show()
        self.preview_notice.warn(AI_NOT_SENT)

    def _save_preview(self) -> None:
        if self.preview is None:
            return
        self.saveRequested.emit(
            ToolOutput(
                data=json.dumps(self.preview, indent=2).encode("utf-8"),
                file_name=safe_export_stem(
                    "CloneOne_AI_review_request_preview", fallback="ai_review_preview"
                )
                + ".json",
                mime="application/json",
            )
        )
