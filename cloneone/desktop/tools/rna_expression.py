"""RNA Expression Cloning as a native screen.

The science is ``cloneone.services.rna_expression`` and
``cloneone.services.rna_analysis``: orientation is resolved, the RNA is
classified from its annotation, an RNA-class- and host-specific expression
architecture is planned, and the RNA-encoding DNA cassette is assembled from
sequences the person supplies. CloneOne adds no promoter, terminator or
processing sequence of its own.
"""

from __future__ import annotations

from copy import deepcopy

from PySide6.QtWidgets import QComboBox, QLabel, QPushButton, QSpinBox, QTextEdit

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.tools.construct_review import ConstructReviewPanel
from cloneone.desktop.tools.evidence_panel import EvidencePanel
from cloneone.desktop.tools.host_selector import HostSelector
from cloneone.desktop.tools.rna_cloning import RnaCloningPanel
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    SEQUENCE_INPUT_HEIGHT,
    FormGroup,
    MetricRow,
    NoticeBar,
    ResultTable,
    SequenceBox,
    plain_button,
)
from cloneone.security import guarded_operation
from cloneone.services.rna_analysis import (
    EUKARYOTIC_DOMAIN,
    PROKARYOTIC_DOMAIN,
    RNA_SOURCE_TAXA,
    classify_rna_sequence,
    rna_category_options,
    rna_source_domain,
    rna_subtype_options,
)
from cloneone.services.rna_expression import (
    PARTIAL_BOUNDARY_WARNING,
    RNA_COMPARTMENTS,
    RNA_INPUT_ORIENTATIONS,
    RNA_OBJECTIVES,
    RNA_OPTIMIZATION_MODES,
    RNA_SEQUENCE_SCOPES,
    RNA_STOP_OPTIONS,
    RNA_TERMINATOR_MODES,
    RNAExpressionRequest,
    annotate_rna_cassette,
    assemble_rna_expression_cassette,
    cassette_fasta,
    plan_rna_expression,
    resolve_rna_expression_sequence,
    rna_expression_plan_csv,
    rna_feature_choices,
    rna_feature_label,
)
from cloneone.services.scientific_evidence import evidence_rna_features

METHOD = (
    "<b>RNA-expression evidence and limitations</b><br>"
    "&bull; The architecture is selected from explicit RNA-class, host and objective rules; it "
    "does not substitute for host-, vector- and RNA-family-specific experimental validation.<br>"
    "&bull; The RNA gene sequence is preserved by default; no CDS codon optimization is "
    "performed, and no promoter, terminator or processing sequence is supplied by CloneOne.<br>"
    "&bull; Primary-transcript boundaries stay UNVERIFIED until initiation and termination are "
    "defined on the chosen vector."
)
NOT_NUCLEIC = "RNA Expression Cloning runs on a DNA or RNA sequence."
NO_RNA_FEATURE = (
    "Import a coordinate-assigned RNA annotation or choose the whole record explicitly."
)
NO_INSERT_TERMINATOR = "Supply the selected terminator/3′ context DNA before finalizing."
MANUAL_CATEGORY_NOTE = (
    "Selected RNA category is recorded separately from annotation/model evidence."
)
UNRESOLVED_HOST = "Resolve the expression host before planning the architecture."


class RnaExpressionScreen(ToolScreen):
    route = "rna-expression-cloning"
    title = "RNA Expression Cloning"
    description = (
        "Resolve the orientation of an RNA gene, plan an RNA-class- and host-specific expression "
        "architecture, and assemble an RNA-encoding DNA cassette from sequences you supply."
    )
    run_label = "Prepare RNA expression architecture"
    method_text = METHOD
    input_title = "1  Gene / RNA sequence"

    def __init__(self, store, item_id=None, parent=None):
        self.resolved: dict | None = None
        self.classification: dict | None = None
        self.cassette: SequenceDocument | None = None
        self.construct = None
        self.handoff_button = None
        self.review_panel = None
        self.preferred_method = ""
        self.available_features: list = []
        super().__init__(store, item_id=item_id, parent=parent)

    def set_cloning_method(self, method: str) -> None:
        """Open the cloning stage on this strategy, now or when it appears."""

        self.preferred_method = str(method or "")
        panel = getattr(self, "cloning_panel", None)
        if panel is not None:
            index = panel.method_box.findData(self.preferred_method)
            if index >= 0:
                panel.method_box.setCurrentIndex(index)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        self._build_category_group()
        self._build_context_group()
        self._build_host_group()
        # Only once every group exists: the category boxes drive the rest.
        self._follow_taxon()

    def _build_category_group(self) -> None:
        group = self.add_settings_group("2  RNA source and category")
        self.taxon_box = QComboBox()
        for taxon in RNA_SOURCE_TAXA:
            self.taxon_box.addItem(taxon, taxon)
        self.taxon_box.currentIndexChanged.connect(lambda _index: self._follow_taxon())
        group.add_row("RNA source taxon", self.taxon_box)
        self.class_box = QComboBox()
        self.class_box.currentIndexChanged.connect(lambda _index: self._follow_class())
        group.add_row("RNA category", self.class_box)
        self.subtype_box = QComboBox()
        group.add_row("RNA subtype", self.subtype_box)

    def _build_context_group(self) -> None:
        group = self.add_settings_group("3  Sequence orientation and RNA expression context")
        self.evidence_panel = EvidencePanel("DNA")
        self.evidence_panel.fileRequested.connect(self._choose_evidence_file)
        self.evidence_panel.evidenceChanged.connect(self._read_features)
        group.add_widget(self.evidence_panel)

        self.scope_box = QComboBox()
        for scope in RNA_SEQUENCE_SCOPES:
            self.scope_box.addItem(scope, scope)
        self.scope_box.currentIndexChanged.connect(lambda _index: self._resolve())
        group.add_row("RNA sequence scope", self.scope_box)

        self.feature_box = QComboBox()
        self.feature_box.currentIndexChanged.connect(lambda _index: self._resolve())
        self.feature_row = group.add_row("RNA feature", self.feature_box)
        self.feature_label = group.label_for(self.feature_box)

        self.orientation_box = QComboBox()
        for orientation in RNA_INPUT_ORIENTATIONS:
            self.orientation_box.addItem(orientation, orientation)
        self.orientation_box.currentIndexChanged.connect(lambda _index: self._resolve())
        group.add_row("How is the supplied sequence oriented?", self.orientation_box)

        self.flank5_spin = QSpinBox()
        self.flank5_spin.setRange(0, 10000)
        self.flank5_spin.valueChanged.connect(lambda _value: self._resolve())
        self.flank5_row = group.add_row("5′ precursor flank (nt)", self.flank5_spin)
        self.flank5_label = group.label_for(self.flank5_spin)
        self.flank3_spin = QSpinBox()
        self.flank3_spin.setRange(0, 10000)
        self.flank3_spin.valueChanged.connect(lambda _value: self._resolve())
        self.flank3_row = group.add_row("3′ precursor flank (nt)", self.flank3_spin)
        self.flank3_label = group.label_for(self.flank3_spin)

        self.basis_label = QLabel("")
        self.basis_label.setObjectName("muted")
        self.basis_label.setWordWrap(True)
        group.add_widget(self.basis_label)
        self.resolve_notice = NoticeBar()
        group.add_widget(self.resolve_notice)
        self.evidence_label = QLabel("")
        self.evidence_label.setObjectName("muted")
        self.evidence_label.setWordWrap(True)
        group.add_widget(self.evidence_label)

        self.compartment_box = QComboBox()
        for compartment in RNA_COMPARTMENTS:
            self.compartment_box.addItem(compartment, compartment)
        group.add_row("Intended RNA compartment", self.compartment_box)
        self._follow_scope()

    def _build_host_group(self) -> None:
        group = self.add_settings_group("4  Host and objective")
        self.host_selector = HostSelector()
        self.host_selector.hostChanged.connect(self._refresh_ready)
        group.add_widget(self.host_selector)
        self.objective_box = QComboBox()
        for objective in RNA_OBJECTIVES:
            self.objective_box.addItem(objective, objective)
        group.add_row("Experimental objective", self.objective_box)
        self.policy_box = QComboBox()
        for mode in RNA_OPTIMIZATION_MODES:
            self.policy_box.addItem(mode, mode)
        group.add_row("RNA expression optimization policy", self.policy_box)

    # -- the settings react ------------------------------------------------

    def _follow_taxon(self) -> None:
        classes = rna_category_options(self.source_taxon())
        wanted = self.class_box.currentData()
        if wanted not in classes:
            wanted = (
                "Other ncRNA / uncertain" if "Other ncRNA / uncertain" in classes else classes[0]
            )
        self.class_box.blockSignals(True)
        self.class_box.clear()
        for name in classes:
            self.class_box.addItem(name, name)
        self.class_box.setCurrentIndex(classes.index(wanted))
        self.class_box.blockSignals(False)
        self._follow_class()

    def _follow_class(self) -> None:
        subtypes = rna_subtype_options(self.source_taxon(), self.rna_class())
        wanted = self.subtype_box.currentData()
        if wanted not in subtypes:
            wanted = subtypes[0]
        self.subtype_box.blockSignals(True)
        self.subtype_box.clear()
        for name in subtypes:
            self.subtype_box.addItem(name, name)
        self.subtype_box.setCurrentIndex(subtypes.index(wanted))
        self.subtype_box.blockSignals(False)
        self._resolve()

    def _follow_scope(self) -> None:
        extracting = self.scope_box.currentData() == RNA_SEQUENCE_SCOPES[1]
        for widget in (self.feature_row, self.feature_label):
            widget.setVisible(extracting)
        for widget in (self.flank5_row, self.flank5_label, self.flank3_row, self.flank3_label):
            widget.setVisible(extracting and self.feature_box.count() > 0)

    # -- what the settings say ---------------------------------------------

    def source_taxon(self) -> str:
        return str(self.taxon_box.currentData())

    def rna_class(self) -> str:
        return str(self.class_box.currentData())

    def subtype(self) -> str:
        return str(self.subtype_box.currentData())

    def orientation(self) -> str:
        return str(self.orientation_box.currentData())

    def compartment(self) -> str:
        return str(self.compartment_box.currentData())

    def objective(self) -> str:
        return str(self.objective_box.currentData())

    def optimization_mode(self) -> str:
        return str(self.policy_box.currentData())

    def feature_index(self) -> int | None:
        if self.scope_box.currentData() != RNA_SEQUENCE_SCOPES[1]:
            return None
        data = self.feature_box.currentData()
        return None if data is None else int(data)

    # -- reading the record ------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}:
            self.run_bar.set_ready(False, NOT_NUCLEIC)
            return
        self.evidence_panel.set_sequence(document.sequence)
        self._read_features()

    def _choose_evidence_file(self, which: str) -> None:
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            extensions=self.evidence_panel.wanted_extensions(which),
            title="Choose an evidence file",
            parent=self.window(),
        )
        self._evidence_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            record = self.store.index.get(dialog.chosen_id)
            if record is None:
                return
            data = (self.store.root / record.rel_path).read_bytes()
            self.evidence_panel.set_file(which, record.name, data)

        dialog.finished.connect(chosen)
        dialog.open()

    def _read_features(self) -> None:
        """The record's own features plus anything an imported model adds."""

        if self.document is None:
            return
        imported = self.evidence_panel.package or {}
        self.available_features = list(self.document.features) + evidence_rna_features(imported)
        candidates = rna_feature_choices(self.available_features)
        self.feature_box.blockSignals(True)
        self.feature_box.clear()
        for index in candidates:
            self.feature_box.addItem(rna_feature_label(self.available_features[index]), index)
        self.feature_box.blockSignals(False)
        self.scope_box.blockSignals(True)
        self.scope_box.setCurrentIndex(1 if candidates else 0)
        self.scope_box.blockSignals(False)
        self.orientation_box.blockSignals(True)
        self.orientation_box.setCurrentIndex(3 if candidates else 0)
        self.orientation_box.blockSignals(False)
        self._resolve()

    def _resolve(self) -> None:
        """Resolve the RNA from the record, and say on what basis."""

        self._follow_scope()
        if self.document is None or self.document.molecule_type not in {
            MoleculeType.DNA,
            MoleculeType.RNA,
        }:
            return
        self.resolve_notice.clear()
        index = self.feature_index()
        if self.scope_box.currentData() == RNA_SEQUENCE_SCOPES[1] and index is None:
            self.resolved = None
            self.basis_label.setText("")
            self.resolve_notice.inform(NO_RNA_FEATURE)
            self._refresh_ready()
            return
        try:
            with guarded_operation("rna_analysis", self.document.length):
                self.resolved = resolve_rna_expression_sequence(
                    self.document.sequence,
                    molecule_type=self.document.molecule_type,
                    orientation=self.orientation(),
                    features=self.available_features,
                    feature_index=index,
                    selection_mode="feature" if index is not None else "whole_record",
                    flank_5=self.flank5_spin.value(),
                    flank_3=self.flank3_spin.value(),
                )
        except ValueError as exc:
            self.resolved = None
            self.basis_label.setText("")
            self.resolve_notice.fail(str(exc))
            self._refresh_ready()
            return
        self.basis_label.setText(self.resolved["basis"])
        if self.resolved["partial"]:
            self.resolve_notice.warn(PARTIAL_BOUNDARY_WARNING)
        self._classify()
        self._refresh_ready()

    def _classify(self) -> None:
        """What the annotation says the RNA is, kept apart from what was chosen."""

        document = deepcopy(self.document)
        document.sequence = self.resolved["dna_insert"]
        index = self.feature_index()
        if index is not None:
            document.features = [self.available_features[index]]
        envelope = classify_rna_sequence(document, domain=rna_source_domain(self.source_taxon()))
        self.classification = envelope.results["classification"]
        text = (
            f"RNA evidence: {self.classification['rna_class']} · "
            f"{self.classification['subtype']} · {self.classification['basis']}"
        )
        if self.manual_override():
            text = f"{text}\n{MANUAL_CATEGORY_NOTE}"
        self.evidence_label.setText(text)

    def manual_override(self) -> bool:
        """True when the chosen category differs from the annotation's evidence."""

        if not self.classification:
            return False
        return (
            self.rna_class() != self.classification["rna_class"]
            or self.subtype() != self.classification["subtype"]
        )

    def domain(self) -> str:
        system = self.host_selector.recipient().get("system")
        return PROKARYOTIC_DOMAIN if system == "prokaryotic" else EUKARYOTIC_DOMAIN

    def _refresh_ready(self) -> None:
        if self.document is None or self.document.molecule_type not in {
            MoleculeType.DNA,
            MoleculeType.RNA,
        }:
            return
        if self.resolved is None:
            self.run_bar.set_ready(False, self.resolve_notice.text() or NO_RNA_FEATURE)
            return
        if self.host_selector.recipient().get("status") != "resolved":
            self.run_bar.set_ready(False, UNRESOLVED_HOST)
            return
        self.run_bar.set_ready(True, "")

    # -- planning the architecture -----------------------------------------

    def read_settings(self) -> dict:
        recipient = self.host_selector.recipient()
        return {
            "domain": self.domain(),
            "rna_class": self.rna_class(),
            "subtype": self.subtype(),
            "host": recipient["name"],
            "objective": self.objective(),
            "optimization_mode": self.optimization_mode(),
            "source_taxon": self.source_taxon(),
            "compartment": self.compartment(),
            "recipient": recipient,
        }

    def running_text(self) -> str:
        return "Planning the RNA expression architecture…"

    def run(self, document, settings):
        plan = plan_rna_expression(RNAExpressionRequest(**settings))
        plan.input_ids = [document.record_id]
        plan.settings.update(
            classification=dict(self.classification or {}),
            manual_override=self.manual_override(),
        )
        return plan

    # -- the plan, then the cassette ---------------------------------------

    def show_results(self, plan) -> None:
        self.cassette = None
        self.construct = None
        self.handoff_button = None
        self.review_panel = None
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(
            [
                ("Polymerase", str(plan.results.get("polymerase", ""))),
                ("RNA insert", f"{len(self.resolved['dna_insert']):,} bp"),
                ("Insert components", str(len(plan.results.get("components", [])))),
                ("Vector requirements", str(len(plan.results.get("vector_requirements", [])))),
            ]
        )
        for warning in plan.warnings:
            self.notice.warn(warning)

        self.architecture_table = ResultTable(empty_text="This plan asks for no extra component.")
        self.add_result_section(
            "Planned expression architecture", self.architecture_table, shown=True
        )
        self.architecture_table.show_rows(self._architecture_rows(plan))

        self.plan_notes = QLabel(
            f"{plan.results.get('system', '')}\n"
            f"Compatibility: {plan.results.get('compatibility', '')}\n"
            f"Objective scope: {plan.results.get('objective_scope', '')}\n"
            f"Architecture status: {plan.results.get('architecture_status', '')}"
        )
        self.plan_notes.setWordWrap(True)
        self.plan_notes.setObjectName("muted")
        self.add_result_section("Plan notes and policies", self.plan_notes)

        self.insert_box = SequenceBox()
        self.add_result_section("RNA insert to clone", self.insert_box)
        self.insert_box.set_sequence(self.resolved["dna_insert"])

        self._build_cassette_group(plan)
        self.add_save_button(
            "Save RNA expression plan as CSV to library",
            lambda: ToolOutput(
                data=rna_expression_plan_csv(self.result).encode("utf-8"),
                file_name=f"{self.document.name}_rna_expression_plan.csv",
                mime="text/csv",
            ),
        )
        self.method_box.setText(METHOD + self._reference_lines(plan))

    @staticmethod
    def _architecture_rows(plan) -> list[dict]:
        rows = []
        for component in plan.results.get("components", []):
            rows.append(
                {
                    "Part": component["name"],
                    "Role": component["role"],
                    "Supplied in": "RNA cassette",
                    "Required": bool(component.get("required")),
                    "Why": component.get("rationale", ""),
                }
            )
        for component in plan.results.get("vector_requirements", []):
            rows.append(
                {
                    "Part": component["name"],
                    "Role": component["role"],
                    "Supplied in": str(component.get("source_preference") or "expression vector"),
                    "Required": bool(component.get("required_for_expression")),
                    "Why": component.get("rationale", ""),
                }
            )
        return rows

    def _build_cassette_group(self, plan) -> None:
        """Step 3 of the web page: the sequences the person supplies, then Finalize."""

        group = FormGroup("5  RNA expression cassette preparation")
        self.cassette_group = group
        self.add_result_widget(group)
        self.component_boxes: dict[str, QTextEdit] = {}
        context_components = [
            component
            for component in plan.results.get("components", [])
            if component.get("role") != "rna_gene"
        ]
        for component in context_components:
            box = QTextEdit()
            box.setAcceptRichText(False)
            box.setFixedHeight(SEQUENCE_INPUT_HEIGHT)
            box.setPlaceholderText("Paste RNA-specific processing/context DNA sequence…")
            box.setToolTip(str(component.get("rationale", "")))
            required = "required" if component.get("required") else "optional"
            group.add_row(f"{component['name']} DNA ({required})", box)
            self.component_boxes[str(component["role"])] = box

        self.terminator_box = QComboBox()
        for mode in RNA_TERMINATOR_MODES:
            self.terminator_box.addItem(mode, mode)
        self.terminator_box.currentIndexChanged.connect(lambda _index: self._follow_terminator())
        group.add_row("Transcription terminator / 3′ boundary", self.terminator_box)
        self.stop_box = QComboBox()
        for option in RNA_STOP_OPTIONS:
            self.stop_box.addItem(option, option)
        self.stop_box.setToolTip(
            "A stop codon is not a transcription terminator. Translate a defined CDS in the CDS "
            "workflow."
        )
        group.add_row("Terminal stop codon", self.stop_box)
        self.terminator_text = QTextEdit()
        self.terminator_text.setAcceptRichText(False)
        self.terminator_text.setFixedHeight(60)
        self.terminator_text.setPlaceholderText(
            "Paste the terminator or required 3′ boundary/context DNA…"
        )
        self.terminator_row = group.add_row("Terminator / 3′ boundary DNA", self.terminator_text)
        self.terminator_label = group.label_for(self.terminator_text)

        self.cassette_button = QPushButton("Finalize RNA cassette")
        self.cassette_button.setObjectName("primary")
        self.cassette_button.clicked.connect(self._finalize_cassette)
        group.add_widget(self.cassette_button)
        self.cassette_notice = NoticeBar()
        group.add_widget(self.cassette_notice)
        self._follow_terminator()

    def _follow_terminator(self) -> None:
        wanted = self.terminator_box.currentData() != RNA_TERMINATOR_MODES[0]
        for widget in (self.terminator_row, self.terminator_label):
            widget.setVisible(wanted)

    def component_sequences(self) -> dict[str, str]:
        sequences = {role: box.toPlainText().strip() for role, box in self.component_boxes.items()}
        if self.terminator_box.currentData() != RNA_TERMINATOR_MODES[0]:
            sequences["terminator"] = self.terminator_text.toPlainText().strip()
        return {role: text for role, text in sequences.items() if text}

    def _finalize_cassette(self) -> None:
        """Assemble the RNA-encoding DNA cassette from the supplied sequences."""

        self.cassette_notice.clear()
        terminator_mode = str(self.terminator_box.currentData())
        sequences = self.component_sequences()
        try:
            if terminator_mode != RNA_TERMINATOR_MODES[0] and not sequences.get("terminator"):
                raise ValueError(NO_INSERT_TERMINATOR)
            cassette = assemble_rna_expression_cassette(
                name=self.document.name,
                rna_sequence=self.resolved["dna_insert"],
                component_sequences=sequences,
                required_components=list(self.result.results.get("components", [])),
            )
        except Exception as exc:  # noqa: BLE001 - the science's own message is shown.
            self.cassette_notice.fail(str(exc))
            return
        source = deepcopy(self.document)
        source.features = self.available_features
        cassette = annotate_rna_cassette(cassette, source, self.resolved)
        imported = self.evidence_panel.package
        if imported:
            cassette.annotations["source_model_evidence"] = deepcopy(imported)
        cassette.annotations.update(
            {
                "rna_input_orientation": self.orientation(),
                "expression_settings": dict(self.result.settings),
                "polymerase": self.result.results["polymerase"],
                "resolved_input": self.resolved,
                "mature_rna": self.resolved["mature_rna"],
                "primary_transcript_status": (
                    "UNVERIFIED until initiation/termination boundaries are defined"
                ),
                "source_strand": self.resolved["source_strand"],
                "intended_rna_transcript": self.resolved["rna_transcript"],
                "vector_promoter_terminator_not_bundled": (
                    terminator_mode == RNA_TERMINATOR_MODES[0]
                ),
                "terminator_source": terminator_mode,
                "translation_stop_codon": str(self.stop_box.currentData()),
            }
        )
        self.cassette = cassette
        self.cassette_notice.inform(
            f"{cassette.name} cassette prepared: {cassette.length:,} bp. Continue below."
        )
        self._show_cassette()

    def _show_cassette(self) -> None:
        """The finalized cassette, and the cloning stage it feeds."""

        if "Save RNA cassette as FASTA to library" in self._save_buttons:
            self.cassette_box.set_sequence(self.cassette.sequence)
            self.cloning_panel.set_cassette(self.cassette, self.result)
        if self.preferred_method:
            self.set_cloning_method(self.preferred_method)
            return
        self.cassette_box = SequenceBox()
        self.add_result_section("Prepared RNA cassette", self.cassette_box, shown=True)
        self.cassette_box.set_sequence(self.cassette.sequence)
        self.add_save_button(
            "Save RNA cassette as FASTA to library",
            lambda: ToolOutput(
                data=cassette_fasta(self.cassette).encode("utf-8"),
                file_name=f"{self.cassette.name}_rna_cassette.fasta",
                mime="text/plain",
            ),
        )
        self.cloning_panel = RnaCloningPanel(self.store)
        self.cloning_panel.saveRequested.connect(
            lambda output: self.resultProduced.emit(output, self.input_ids())
        )
        self.cloning_panel.constructReady.connect(self._on_construct)
        self.add_result_widget(self.cloning_panel)
        self.cloning_panel.set_cassette(self.cassette, self.result)
        if self.preferred_method:
            self.set_cloning_method(self.preferred_method)

    def _on_construct(self, construct) -> None:
        """The ligated construct goes straight into its validation stage."""

        self.construct = construct
        if self.review_panel is None:
            self.review_panel = ConstructReviewPanel(rna=True)
            self.review_panel.saveRequested.connect(
                lambda output: self.resultProduced.emit(output, self.input_ids())
            )
            self.add_result_section("Final Construct Validation", self.review_panel, shown=True)
        self.review_panel.load(
            construct, circular=(construct.metadata or {}).get("topology") == "circular"
        )
        self.cassette_notice.inform(
            f"Final RNA construct: {len(construct.sequence):,} bp. "
            "Save it, or open it in another tool for validation."
        )
        if self.handoff_button is not None:
            return
        self.handoff_button = plain_button("Open this construct in Illustrate Plasmid/Vector")
        self.handoff_button.clicked.connect(self._hand_off)
        self.add_result_widget(self.handoff_button)

    def _hand_off(self) -> None:
        if self.construct is None:
            return
        document = SequenceDocument(
            name=str((self.construct.metadata or {}).get("goi_name") or self.cassette.name)
            + "_construct",
            sequence=self.construct.sequence,
            molecule_type=MoleculeType.DNA,
            topology=str((self.construct.metadata or {}).get("topology") or "circular"),
            features=list(self.construct.features),
        )
        self.handoffRequested.emit(
            "plasmid-map",
            {
                "document": document,
                "label": f"{document.name} · construct, not saved yet",
                "input_ids": self.input_ids(),
            },
        )

    @staticmethod
    def _reference_lines(plan) -> str:
        if not plan.references:
            return ""
        links = "".join(
            f"<br>&bull; <a href='{reference.url}'>{reference.citation or reference.title}</a>"
            for reference in plan.references
        )
        return f"<br><br><b>References</b>{links}"
