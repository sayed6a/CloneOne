"""Sequenced Construct Validation as a native screen.

The expected construct is a library item; the sequencing results are library
items too. Everything scientific is the existing engines: ``sanger_tools``
trims, aligns and calls clones, ``ab1_tools`` reads chromatograms,
``verification_export_tools`` anchors a whole-plasmid assembly to the
backbone, and ``report_tools``/``project_tools`` build the report and the
project package.
"""

from __future__ import annotations

import json

from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QTextEdit,
    QWidget,
)

from cloneone import __version__
from cloneone.core.contracts import MoleculeType
from cloneone.desktop.item_reader import read_item
from cloneone.desktop.tools.item_picker import TRACE_AND_SEQUENCE
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    Disclosure,
    EditableTable,
    FormGroup,
    MetricRow,
    NoticeBar,
    ResultTable,
    SequenceBox,
    SvgFigure,
)
from cloneone.legacy.ab1_tools import parse_ab1_bytes, quality_summary, suggested_trim
from cloneone.legacy.alignment_tools import compare_sequences
from cloneone.legacy.project_tools import build_project_package
from cloneone.legacy.report_tools import build_cloneone_pdf, clone_results_csv
from cloneone.legacy.sanger_tools import (
    align_many,
    clone_level_results,
    combined_coverage,
    infer_clone_group,
    trim_sanger_sequence,
)
from cloneone.legacy.verification_export_tools import (
    comparison_region_summary,
    identify_reference_regions,
    orient_query_by_backbone,
)
from cloneone.legacy.visualization import coverage_svg, sanger_tracks_svg
from cloneone.services.verification_tables import (
    ASSEMBLY_DIFFERS,
    ASSEMBLY_PASS,
    BOTH_ORIENTATIONS,
    NO_CONFLICT,
    NO_GOI_ANNOTATION,
    PACKAGE_NOTE,
    VALIDATION_METHOD_NOTE,
    VERIFICATION_MODES,
    WHOLE_PLASMID_NOTE,
    ab1_quality_metrics,
    alignment_preparation_rows,
    clone_summary_rows,
    clone_verdict_metrics,
    conflict_rows,
    coverage_metrics,
    fastq_note,
    read_alignment_rows,
    read_assignment_rows,
    reference_component_rows,
    variant_rows,
)

METHOD = (
    "<b>Sequencing validation method and limitations</b><br>"
    f"&bull; {VALIDATION_METHOD_NOTE}<br>"
    f"&bull; {BOTH_ORIENTATIONS}"
)
NOT_DNA = "Validation compares sequencing results against a DNA construct."
NO_READS = "Add the sequencing results from your library."
NO_ASSEMBLY = "Choose the sequenced vector from your library."


class SequencedValidationScreen(ToolScreen):
    route = "sequenced-construct-validation"
    title = "Sequenced Construct Validation"
    description = (
        "Compare sequencing results against the construct you expected: multiple Sanger reads, "
        "AB1 chromatograms, or a whole-plasmid assembly."
    )
    run_label = "Align and verify"
    method_text = METHOD
    input_title = "1  Reference Construct"

    def __init__(self, store, item_id=None, parent=None):
        self.reads: list[dict] = []
        self.read_ids: list[str] = []
        self.traces: list = []
        self.assembly = None
        self.assembly_item_id: str | None = None
        self.alignments: list = []
        self.depth: list[int] = []
        self.clone_results: list[dict] = []
        self.confirmation: dict | None = None
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        self._build_reference_group()
        self._build_mode_group()
        self._build_sanger_group()
        self._build_assembly_group()
        self._follow_mode()

    def _build_reference_group(self) -> None:
        group = self.add_settings_group("2  Reference Construct region")
        self.goi_box = QComboBox()
        self.goi_box.currentIndexChanged.connect(lambda _index: self._follow_goi())
        group.add_row("GOI annotation in the expected vector", self.goi_box)
        self.goi_notice = NoticeBar()
        group.add_widget(self.goi_notice)
        self.reference_table = ResultTable(empty_text="No reference has been read yet.")
        self.reference_table.fit_to_rows(6)
        group.add_widget(self.reference_table)

    def _build_mode_group(self) -> None:
        group = self.add_settings_group("3  Verification mode")
        self.mode_box = QComboBox()
        for mode in VERIFICATION_MODES:
            self.mode_box.addItem(mode, mode)
        self.mode_box.currentIndexChanged.connect(lambda _index: self._follow_mode())
        group.add_row("Verification mode", self.mode_box)
        self.mode_note = QLabel("")
        self.mode_note.setObjectName("muted")
        self.mode_note.setWordWrap(True)
        group.add_widget(self.mode_note)

    def _build_sanger_group(self) -> None:
        group = FormGroup("4  Sequencing results and calling settings")
        self.sanger_group = group
        self._settings_layout.addWidget(group)
        row = QWidget()
        line = QHBoxLayout(row)
        line.setContentsMargins(0, 0, 0, 0)
        self.add_reads_button = QPushButton("Add sequencing results from library…")
        self.add_reads_button.clicked.connect(self._choose_reads)
        self.clear_reads_button = QPushButton("Clear")
        self.clear_reads_button.clicked.connect(self._clear_reads)
        line.addWidget(self.add_reads_button)
        line.addWidget(self.clear_reads_button)
        line.addStretch(1)
        group.add_widget(row)
        # The clone each read belongs to is a judgement the person makes, so
        # the Clone column is theirs to edit, as the web page's editor is.
        self.read_table = EditableTable(editable=("Clone",))
        self.read_table.show_rows([])
        group.add_widget(self.read_table)

        self.settings_section = Disclosure("Sanger preprocessing and calling settings")
        group.add_widget(self.settings_section)
        self.trim_first = self._spin(0, 100, 15)
        self.trim_last = self._spin(0, 100, 20)
        self.identity_spin = QDoubleSpinBox()
        self.identity_spin.setRange(80.0, 100.0)
        self.identity_spin.setSingleStep(0.1)
        self.identity_spin.setValue(98.0)
        self.flank_spin = self._spin(5, 100, 20)
        self.support_spin = self._spin(1, 10, 2)
        self.fraction_spin = QDoubleSpinBox()
        self.fraction_spin.setRange(0.50, 1.00)
        self.fraction_spin.setSingleStep(0.01)
        self.fraction_spin.setValue(0.67)
        for label, widget in (
            ("Trim first bases", self.trim_first),
            ("Trim last bases", self.trim_last),
            ("Minimum read identity %", self.identity_spin),
            ("Junction flank (bp)", self.flank_spin),
            ("Reads required to confirm a change", self.support_spin),
            ("Consensus fraction", self.fraction_spin),
        ):
            holder = QWidget()
            line = QHBoxLayout(holder)
            line.setContentsMargins(0, 0, 0, 0)
            caption = QLabel(label)
            caption.setMinimumWidth(240)
            line.addWidget(caption)
            line.addWidget(widget, 1)
            self.settings_section.add_widget(holder)
        for widget in (self.trim_first, self.trim_last):
            widget.valueChanged.connect(lambda _value: self._read_sequences())

    @staticmethod
    def _spin(low: int, high: int, value: int) -> QSpinBox:
        spin = QSpinBox()
        spin.setRange(low, high)
        spin.setValue(value)
        return spin

    def _build_assembly_group(self) -> None:
        group = FormGroup("4  Sequenced vector")
        self.assembly_group = group
        self._settings_layout.addWidget(group)
        note = QLabel(WHOLE_PLASMID_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        group.add_widget(note)
        row = QWidget()
        line = QHBoxLayout(row)
        line.setContentsMargins(0, 0, 0, 0)
        self.assembly_label = QLabel("No sequenced vector chosen.")
        self.assembly_label.setWordWrap(True)
        self.choose_assembly_button = QPushButton("Choose sequenced vector from library…")
        self.choose_assembly_button.clicked.connect(self._choose_assembly)
        line.addWidget(self.assembly_label, 1)
        line.addWidget(self.choose_assembly_button)
        group.add_widget(row)

    # -- the expected construct --------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, NOT_DNA)
            return
        self.goi_box.blockSignals(True)
        self.goi_box.clear()
        self.goi_box.addItem("Whole construct", None)
        for index, feature in enumerate(document.features):
            if str(feature.get("type") or "").lower() not in {"cds", "gene", "misc_feature"}:
                continue
            label = str(feature.get("label") or feature.get("type") or f"feature_{index + 1}")
            start = int(feature.get("start", 0) or 0)
            end = int(feature.get("end", 0) or 0)
            self.goi_box.addItem(f"{label} — {start + 1:,}–{end:,} bp", index)
        self.goi_box.blockSignals(False)
        if self.goi_box.count() > 1:
            self.goi_box.setCurrentIndex(1)
        self._follow_goi()

    def goi_feature(self) -> dict | None:
        index = self.goi_box.currentData()
        if index is None or self.document is None:
            return None
        return self.document.features[int(index)]

    def junctions(self) -> tuple[int, int]:
        """The region the clones are judged on: the GOI, or the whole construct."""

        feature = self.goi_feature()
        if feature is None:
            return 0, len(self.document.sequence) if self.document else 0
        return int(feature.get("start", 0) or 0), int(feature.get("end", 0) or 0)

    def regions(self):
        left, right = self.junctions()
        return identify_reference_regions(
            self.document.sequence,
            list(self.document.features),
            dict(self.document.annotations),
            left,
            right,
        )

    def _follow_goi(self) -> None:
        self.goi_notice.clear()
        if self.document is None:
            return
        if self.goi_box.count() <= 1:
            self.goi_notice.warn(NO_GOI_ANNOTATION)
        self.reference_table.show_rows(reference_component_rows(self.regions()))
        self._refresh_ready()

    # -- the sequencing results --------------------------------------------

    def _choose_reads(self) -> None:
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            extensions=TRACE_AND_SEQUENCE,
            title="Choose a sequencing result",
            parent=self.window(),
        )
        self._reads_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id or dialog.chosen_id in self.read_ids:
                return
            self.read_ids.append(dialog.chosen_id)
            self._read_sequences()

        dialog.finished.connect(chosen)
        dialog.open()

    def _clear_reads(self) -> None:
        self.read_ids = []
        self.reads = []
        self.traces = []
        self.read_table.show_rows([])
        self._refresh_ready()

    def clone_of(self) -> dict[str, str]:
        """The clone each read is assigned to, as the table now shows it."""

        return {
            str(row["Read"]): str(row["Clone"]).strip() or infer_clone_group(str(row["Read"]))
            for row in self.read_table.rows()
        }

    def _read_sequences(self) -> None:
        """Read and trim every chosen result, in whatever format it arrived."""

        from io import BytesIO, StringIO

        from Bio import SeqIO

        self.reads = []
        self.traces = []
        self.notice.clear()
        for item_id in self.read_ids:
            record = self.store.index.get(item_id)
            if record is None:
                continue
            path = self.store.item_path(record.rel_path)
            suffix = path.suffix.lower().lstrip(".")
            data = path.read_bytes()
            if suffix in {"ab1", "abi"}:
                try:
                    self.traces.append(parse_ab1_bytes(data, record.name))
                except Exception as exc:  # noqa: BLE001 - the reader's message is shown.
                    self.notice.fail(f"{record.name}: {exc}")
                    continue
            fmt = (
                "abi"
                if suffix in {"ab1", "abi"}
                else "fastq"
                if suffix in {"fq", "fastq"}
                else "fasta"
            )
            handle = BytesIO(data) if fmt == "abi" else StringIO(data.decode("utf-8", "replace"))
            try:
                parsed = list(SeqIO.parse(handle, fmt))
            except ValueError as exc:
                self.notice.fail(f"Cannot read {record.name}: {exc}")
                continue
            for entry in parsed:
                sequence = str(entry.seq)
                qualities = entry.letter_annotations.get("phred_quality")
                first, last = self.trim_first.value(), self.trim_last.value()
                if qualities is not None:
                    qualities = qualities[first : len(sequence) - last if last else None]
                trimmed = trim_sanger_sequence(sequence, first, last)
                if not trimmed:
                    continue
                name = record.name if len(parsed) == 1 else f"{record.name}:{entry.id}"
                self.reads.append(
                    {
                        "Read": name,
                        "Clone": infer_clone_group(record.name),
                        "Sequence": trimmed,
                        "Original length": len(sequence),
                        "Trimmed length": len(trimmed),
                        "Qualities": qualities,
                    }
                )
        self.read_table.show_rows(read_assignment_rows(self.reads))
        self._refresh_ready()

    def _choose_assembly(self) -> None:
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store, title="Choose the sequenced vector", parent=self.window()
        )
        self._assembly_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            record = self.store.index.get(dialog.chosen_id)
            if record is None:
                return
            content = read_item(self.store.item_path(record.rel_path))
            if content.error or not content.documents:
                self.notice.fail(content.error or "CloneOne found no sequence in that file.")
                return
            self.assembly = content.documents[0]
            self.assembly_item_id = record.item_id
            self.assembly_label.setText(
                f"{record.name} · {self.assembly.length:,} bp · {self.assembly.topology}"
            )
            self._refresh_ready()

        dialog.finished.connect(chosen)
        dialog.open()

    # -- the mode ----------------------------------------------------------

    def mode(self) -> str:
        return str(self.mode_box.currentData())

    def _follow_mode(self) -> None:
        mode = self.mode()
        sanger = mode in {VERIFICATION_MODES[0], VERIFICATION_MODES[1]}
        assembly = mode == VERIFICATION_MODES[2]
        self.sanger_group.setVisible(sanger)
        self.assembly_group.setVisible(assembly)
        self.mode_note.setText(
            BOTH_ORIENTATIONS
            if mode == VERIFICATION_MODES[0]
            else fastq_note(__version__)
            if mode == VERIFICATION_MODES[3]
            else ""
        )
        self.mode_note.setVisible(bool(self.mode_note.text()))
        self.run_bar.button.setText(
            {
                VERIFICATION_MODES[0]: "Align and verify all Sanger reads",
                VERIFICATION_MODES[1]: "Read the chromatograms",
                VERIFICATION_MODES[2]: "Confirm sequenced vector",
                VERIFICATION_MODES[3]: "Align and verify",
            }[mode]
        )
        self._refresh_ready()

    def _refresh_ready(self) -> None:
        if self.document is None or self.document.molecule_type is not MoleculeType.DNA:
            return
        mode = self.mode()
        if mode == VERIFICATION_MODES[3]:
            self.run_bar.set_ready(False, fastq_note(__version__))
            return
        if mode == VERIFICATION_MODES[2]:
            ready = self.assembly is not None
            self.run_bar.set_ready(ready, "" if ready else NO_ASSEMBLY)
            return
        if mode == VERIFICATION_MODES[1]:
            ready = bool(self.traces)
            self.run_bar.set_ready(ready, "" if ready else "Add AB1 chromatograms from library.")
            return
        ready = bool(self.reads)
        self.run_bar.set_ready(ready, "" if ready else NO_READS)

    # -- running -----------------------------------------------------------

    def read_settings(self) -> dict:
        return {
            "mode": self.mode(),
            "trim_first": self.trim_first.value(),
            "trim_last": self.trim_last.value(),
            "min_identity": float(self.identity_spin.value()),
            "junction_flank": self.flank_spin.value(),
            "min_support": self.support_spin.value(),
            "min_fraction": float(self.fraction_spin.value()),
        }

    def running_text(self) -> str:
        if self.mode() == VERIFICATION_MODES[2]:
            return "Anchoring to the vector backbone and aligning the complete construct…"
        return "Aligning reads in both orientations…"

    def run(self, document, settings):
        if settings["mode"] == VERIFICATION_MODES[2]:
            return self._confirm_assembly(document)
        if settings["mode"] == VERIFICATION_MODES[1]:
            return {"mode": VERIFICATION_MODES[1], "traces": list(self.traces)}
        return self._verify_sanger(document, settings)

    def _verify_sanger(self, document, settings) -> dict:
        import copy

        expected = document.sequence
        pairs = [(read["Read"], read["Sequence"], read["Qualities"]) for read in self.reads]
        alignments = align_many(expected, pairs)
        depth = combined_coverage(len(expected), alignments)
        left, right = self.junctions()
        # The clone caller groups by alignment name, so the clone travels in it.
        clones = self.clone_of()
        grouped = []
        for alignment in alignments:
            copied = copy.deepcopy(alignment)
            clone = clones.get(alignment.name) or infer_clone_group(alignment.name)
            copied.name = f"{clone}__READ__{alignment.name}"
            grouped.append(copied)
        results = clone_level_results(
            expected,
            grouped,
            left,
            right,
            junction_flank=settings["junction_flank"],
            min_identity=settings["min_identity"],
            min_support=settings["min_support"],
            min_fraction=settings["min_fraction"],
        )
        for result in results:
            result["Clone"] = result["Clone"].split("__READ__")[0]
            for alignment in result["_alignments"]:
                if "__READ__" in alignment.name:
                    alignment.name = alignment.name.split("__READ__", 1)[1]
        return {
            "mode": VERIFICATION_MODES[0],
            "alignments": alignments,
            "depth": depth,
            "clone_results": results,
            "settings": settings,
            "clones": clones,
        }

    def _confirm_assembly(self, document) -> dict:
        regions = self.regions()
        oriented = orient_query_by_backbone(document.sequence, self.assembly.sequence, regions)
        comparison = oriented.get("comparison") or compare_sequences(
            document.sequence, oriented["sequence"]
        )
        return {
            "mode": VERIFICATION_MODES[2],
            "comparison": comparison,
            "regions": regions,
            "query": oriented["sequence"],
            "query_name": self.assembly.name,
            "metadata": {
                "reference_source": "CloneOne library",
                "reference_name": document.name,
                "sequenced_name": self.assembly.name,
                "orientation": oriented["orientation"],
                "circular_rotation_bp": int(oriented["rotation"]),
                "backbone_anchor_matches": int(oriented["anchor_matches"]),
                "reference_annotation_count": len(document.features),
                "goi_coordinate_source": regions.source,
            },
        }

    # -- results -----------------------------------------------------------

    def show_results(self, result) -> None:
        mode = result["mode"]
        if mode == VERIFICATION_MODES[0]:
            self._show_sanger(result)
        elif mode == VERIFICATION_MODES[1]:
            self._show_traces(result)
        else:
            self._show_assembly(result)
        self.method_box.setText(METHOD)

    def _show_sanger(self, result) -> None:
        self.alignments = result["alignments"]
        self.depth = result["depth"]
        self.clone_results = result["clone_results"]
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(clone_verdict_metrics(self.clone_results))

        self.clone_table = ResultTable(empty_text="No clone group was called.")
        self.add_result_section("Clone-level verification", self.clone_table, shown=True)
        self.clone_table.show_rows(clone_summary_rows(self.clone_results))

        self.tracks_figure = SvgFigure()
        self.add_result_section("Read alignment map", self.tracks_figure)
        left, right = self.junctions()
        self.tracks_figure.show_svg(
            sanger_tracks_svg(len(self.document.sequence), self.alignments, left, right)
        )

        self.read_result_table = ResultTable()
        self.add_result_section("Individual reads", self.read_result_table)
        self.read_result_table.show_rows(
            read_alignment_rows(self.alignments, self.result["clones"])
        )

        self.coverage_figure = SvgFigure()
        self.coverage_metrics = MetricRow()
        holder = QWidget()
        column = QHBoxLayout(holder)
        column.setContentsMargins(0, 0, 0, 0)
        column.addWidget(self.coverage_figure, 1)
        self.add_result_section("Combined coverage", holder)
        self.add_result_widget(self.coverage_metrics)
        self.coverage_figure.show_svg(coverage_svg(self.depth))
        self.coverage_metrics.show_metrics(coverage_metrics(self.depth, len(self.alignments)))

        self.clone_box = QComboBox()
        for clone in self.clone_results:
            self.clone_box.addItem(str(clone["Clone"]), str(clone["Clone"]))
        self.clone_box.currentIndexChanged.connect(lambda _index: self._show_clone())
        inspector = FormGroup("Inspect a clone")
        inspector.add_row("Clone", self.clone_box)
        self.clone_metrics = MetricRow()
        inspector.add_widget(self.clone_metrics)
        self.conflict_table = ResultTable(empty_text=NO_CONFLICT)
        inspector.add_widget(self.conflict_table)
        self.add_result_widget(inspector)
        self._show_clone()

        self.notes_box = QTextEdit()
        self.notes_box.setAcceptRichText(False)
        self.notes_box.setFixedHeight(60)
        self.notes_box.setPlaceholderText(
            "Optional report notes, for example: Clone 02 retained for resequencing."
        )
        notes_group = FormGroup("Report notes")
        notes_group.add_widget(self.notes_box)
        self.add_result_widget(notes_group)
        self._build_sanger_saves()

    def selected_clone(self) -> dict | None:
        name = self.clone_box.currentData()
        return next((r for r in self.clone_results if r["Clone"] == name), None)

    def _show_clone(self) -> None:
        clone = self.selected_clone()
        if clone is None:
            return
        self.clone_metrics.show_metrics(
            [
                ("Result", str(clone["Result"])),
                ("Insert coverage", f"{clone['Insert coverage %']:.1f}%"),
                ("Confirmed changes", str(clone["Confirmed changes"])),
                ("Read conflicts", str(clone["Conflicts"])),
            ]
        )
        self.conflict_table.show_rows(conflict_rows(clone.get("_conflicts", [])))

    def _build_sanger_saves(self) -> None:
        left, right = self.junctions()
        self.add_save_button(
            "Save clone summary as CSV to library",
            lambda: ToolOutput(
                data=clone_results_csv(self.clone_results).encode("utf-8"),
                file_name=f"{self.document.name}_clone_summary.csv",
                mime="text/csv",
            ),
        )
        self.add_save_button(
            "Save verification report as PDF to library",
            lambda: ToolOutput(
                data=build_cloneone_pdf(
                    project_name=self.document.name,
                    reference_name=self.document.name,
                    reference_length=len(self.document.sequence),
                    insert_start=left,
                    insert_end=right,
                    clone_results=self.clone_results,
                    notes=self.notes_box.toPlainText(),
                    mutation_rows=[],
                ),
                file_name=f"{self.document.name}_verification_report.pdf",
                mime="application/pdf",
            ),
        )
        self.add_save_button(
            "Save project JSON to library",
            lambda: ToolOutput(
                data=json.dumps(
                    {
                        "tool": "CloneOne",
                        "version": __version__,
                        "project": self.document.name,
                        "reference_length": len(self.document.sequence),
                        "insert_start_1based": left + 1,
                        "insert_end_1based": right,
                        "settings": self.result["settings"],
                        "clone_results": clone_summary_rows(self.clone_results),
                    },
                    indent=2,
                ).encode("utf-8"),
                file_name=f"{self.document.name}_project.json",
                mime="application/json",
            ),
        )
        self.add_save_button(
            "Save complete project package (.zip) to library",
            lambda: ToolOutput(
                data=build_project_package(
                    project_name=self.document.name,
                    reference_seq=self.document.sequence,
                    insert_start=left,
                    insert_end=right,
                    clone_results=self.clone_results,
                    settings=self.result["settings"],
                    notes=self.notes_box.toPlainText(),
                    ab1_summary=[],
                )[0],
                file_name=f"{self.document.name}_project_package.zip",
                mime="application/zip",
            ),
        )
        caption = QLabel(PACKAGE_NOTE)
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        self.add_result_widget(caption)

    def _show_traces(self, result) -> None:
        """AB1 chromatograms: their quality, and what CloneOne would trim."""

        self.trace_box = QComboBox()
        for trace in result["traces"]:
            self.trace_box.addItem(trace.name, trace.name)
        self.trace_box.currentIndexChanged.connect(lambda _index: self._show_trace())
        group = FormGroup("Chromatogram")
        group.add_row("Trace", self.trace_box)
        self.trace_metrics = MetricRow()
        group.add_widget(self.trace_metrics)
        self.trace_notice = NoticeBar()
        group.add_widget(self.trace_notice)
        self.trace_sequence = SequenceBox()
        group.add_widget(self.trace_sequence)
        self.add_result_widget(group)
        self._show_trace()

    def selected_trace(self):
        name = self.trace_box.currentData()
        return next((trace for trace in self.traces if trace.name == name), None)

    def _show_trace(self) -> None:
        trace = self.selected_trace()
        if trace is None:
            return
        summary = quality_summary(trace.qualities)
        self.trace_metrics.show_metrics(ab1_quality_metrics(trace, summary))
        left, right = suggested_trim(trace.qualities, min_q=20, window=10)
        messages = list(trace.warnings or [])
        messages.append(f"Suggested trimming: {left} bases from the left, {right} from the right.")
        if trace.channel_order_source != "file":
            messages.append(
                f"Trace channel order {trace.channel_order} ({trace.channel_order_source}); "
                "verify peak colours against the sequencing provider's report."
            )
        self.trace_notice.warn("\n".join(messages))
        self.trace_sequence.set_sequence(trace.sequence)

    def _show_assembly(self, result) -> None:
        comparison = result["comparison"]
        self.confirmation = result
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(
            [
                ("Substitutions", str(comparison.substitutions)),
                ("Insertions", str(comparison.insertions)),
                ("Deletions", str(comparison.deletions)),
                ("Sequenced length", f"{len(result['query']):,} bp"),
            ]
        )
        exact = (
            comparison.substitutions == 0
            and comparison.insertions == 0
            and comparison.deletions == 0
        )
        if exact:
            self.notice.inform(ASSEMBLY_PASS)
        else:
            self.notice.warn(ASSEMBLY_DIFFERS)

        self.region_table = ResultTable()
        self.add_result_section(
            "Backbone → GOI → whole-vector confirmation", self.region_table, shown=True
        )
        self.region_table.show_rows(comparison_region_summary(comparison, result["regions"]))

        self.prep_table = ResultTable()
        self.add_result_section("Alignment preparation", self.prep_table)
        self.prep_table.show_rows(alignment_preparation_rows(result["metadata"]))

        self.variant_table = ResultTable(empty_text="No difference was found.")
        self.add_result_section("Sequence differences", self.variant_table)
        self.variant_table.show_rows(variant_rows(comparison.variants))

        self.add_save_button(
            "Save confirmation metadata as JSON to library",
            lambda: ToolOutput(
                data=json.dumps(result["metadata"], indent=2).encode("utf-8"),
                file_name=f"{self.document.name}_confirmation.json",
                mime="application/json",
            ),
        )
        self.add_save_button(
            "Save sequenced vector as FASTA to library",
            lambda: ToolOutput(
                data=f">{result['query_name']}\n{result['query']}\n".encode(),
                file_name=f"{result['query_name']}_oriented.fasta",
                mime="text/plain",
            ),
        )
