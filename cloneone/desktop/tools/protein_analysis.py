"""Protein Sequence Analysis as a native screen.

Every number comes from the same services as the Streamlit page:
``calculate_protein_properties`` for the physicochemical table,
``analyze_expression_hosts`` for the host-aware profile, ``analyze_coding_dna``
for the linked CDS, and ``protein_analysis_pdf`` for the report.
"""

from __future__ import annotations

import re
from copy import deepcopy

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QLabel,
    QPlainTextEdit,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.desktop.tools.evidence_panel import (
    EXPLANATION as EVIDENCE_EXPLANATION,
)
from cloneone.desktop.tools.evidence_panel import EvidencePanel
from cloneone.desktop.tools.host_selector import HostSelector
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    SEQUENCE_INPUT_HEIGHT,
    LineChart,
    MetricRow,
    ResultTable,
    SequenceBox,
)
from cloneone.security import guarded_operation
from cloneone.services import expression_host_analysis as science_expression_host_analysis
from cloneone.services import protein_aggregation as science_protein_aggregation
from cloneone.services import protein_analysis as science_protein_analysis
from cloneone.services import protein_profiling as science_protein_profiling
from cloneone.services import protein_solubility as science_protein_solubility
from cloneone.services.analysis_identity import fingerprint
from cloneone.services.cds_annotations import annotated_cds, translate_annotated_cds
from cloneone.services.expression_host_analysis import EXPRESSION_GOALS, analyze_expression_hosts
from cloneone.services.protein_aggregation import (
    CITATIONS as AGGREGATION_CITATIONS,
)
from cloneone.services.protein_aggregation import (
    HOT_SPOT_THRESHOLD,
    aggrescan,
)
from cloneone.services.protein_aggregation import (
    LIMITATIONS as AGGREGATION_LIMITATIONS,
)
from cloneone.services.protein_analysis import (
    HALF_LIFE_CONTEXTS,
    atomic_rows,
    calculate_protein_properties,
    property_rows,
    protein_analysis_pdf,
)
from cloneone.services.protein_dna_design import analyze_coding_dna
from cloneone.services.protein_profiling import ORIGINS
from cloneone.services.protein_solubility import (
    CITATIONS as SOLUBILITY_CITATIONS,
)
from cloneone.services.protein_solubility import (
    LIMITATIONS as SOLUBILITY_LIMITATIONS,
)
from cloneone.services.protein_solubility import (
    SWI_CITATIONS,
    SWI_LIMITATIONS,
    composition_indicators,
    solubility_weighted_index,
    wilkinson_harrison,
)
from cloneone.services.sequence_io import sequence_metadata

METHOD = (
    "<b>Evidence and calculation notes</b><br>"
    "&bull; Results are sequence-derived estimates. Post-translational modifications, cofactors, "
    "oligomerization and experimental buffer conditions are not modelled.<br>"
    "&bull; Host compatibility is a transparent rule-based interpretation of detected sequence "
    "features, not a probability of soluble expression.<br>"
    "&bull; Sequence-derived flags are kept separate from database-backed domain and function "
    "evidence, which is imported, never inferred."
)
WHOLE_RECORD = "Whole record is a CDS"


class ProteinAnalysisScreen(ToolScreen):
    route = "protein-analysis"
    title = "Protein Sequence Analysis"
    description = (
        "Analyze physicochemical properties and build a conservative, host-aware protein-expression "
        "profile. Sequence-derived flags are kept separate from database-backed domain/function "
        "evidence."
    )
    run_label = "Analyze protein and expression profile"
    method_text = METHOD
    method_sources = (science_protein_analysis, science_protein_solubility, science_protein_aggregation, science_protein_profiling, science_expression_host_analysis,)
    biological_domain = "prokaryotic"

    def __init__(self, store, item_id=None, parent=None):
        self.protein: SequenceDocument | None = None
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        translation = self.add_settings_group("Nucleotide input")
        self.cds_box = QComboBox()
        self.cds_box.currentIndexChanged.connect(lambda _index: self._resolve_protein())
        translation.add_row("Coding sequence to translate", self.cds_box)
        self.input_code = QSpinBox()
        self.input_code.setRange(1, 33)
        self.input_code.setValue(1)
        self.input_code.valueChanged.connect(lambda _value: self._resolve_protein())
        translation.add_row("NCBI genetic code for unannotated CDS", self.input_code)
        self.translation_note = QLabel("")
        self.translation_note.setObjectName("muted")
        self.translation_note.setWordWrap(True)
        translation.add_widget(self.translation_note)
        self.translation_group = translation

        protein = self.add_settings_group("2  Protein sequence")
        self.protein_metrics = MetricRow()
        protein.add_widget(self.protein_metrics)
        self.protein_box = SequenceBox(block=10, per_line=60)
        protein.add_widget(self.protein_box)
        self.product_box = QComboBox()
        self.product_box.currentIndexChanged.connect(lambda _index: self._choose_product())
        self.product_row_label = "Uninterrupted protein product"
        protein.add_row(self.product_row_label, self.product_box)
        self.product_note = QLabel("")
        self.product_note.setObjectName("muted")
        self.product_note.setWordWrap(True)
        protein.add_widget(self.product_note)
        self.protein_group = protein

        context = self.add_settings_group("3  Calculation context")
        self.half_life = QComboBox()
        self.half_life.addItems(list(HALF_LIFE_CONTEXTS))
        self.half_life.setCurrentIndex(min(2, self.half_life.count() - 1))
        context.add_row("Estimated half-life context", self.half_life)
        self.origin_box = QComboBox()
        other = "eukaryotic" if self.biological_domain == "prokaryotic" else "prokaryotic"
        for origin in dict.fromkeys(ORIGINS[self.biological_domain] + ORIGINS[other]):
            self.origin_box.addItem(origin)
        context.add_row("Protein origin / context", self.origin_box)
        self.host_selector = HostSelector(default_system=self.biological_domain)
        self.host_selector.hostChanged.connect(self._update_ready)
        context.add_widget(self.host_selector)

        expression = self.add_settings_group("4  Expression objective")
        self.goal_box = QComboBox()
        self.goal_box.addItems(list(EXPRESSION_GOALS))
        expression.add_row("Desired protein product / compartment", self.goal_box)
        self.glycosylation = QCheckBox(
            "Native-like mammalian glycosylation is required for this product"
        )
        expression.add_widget(self.glycosylation)
        self.linked_cds = QPlainTextEdit()
        self.linked_cds.setPlaceholderText("Matching CDS DNA (5′→3′ coding strand), optional")
        self.linked_cds.setFixedHeight(SEQUENCE_INPUT_HEIGHT)
        expression.add_row("Linked coding DNA", self.linked_cds)
        self.link_code = QSpinBox()
        self.link_code.setRange(1, 33)
        self.link_code.setValue(1)
        expression.add_row("NCBI genetic code of linked CDS", self.link_code)
        self.upstream = QPlainTextEdit()
        self.upstream.setPlaceholderText("5′ transcribed UTR before this CDS, optional")
        self.upstream.setFixedHeight(SEQUENCE_INPUT_HEIGHT)
        expression.add_row("5′ context", self.upstream)

        evidence = self.add_settings_group("5  Model / database evidence")
        self.evidence_panel = EvidencePanel("protein")
        evidence.set_help(EVIDENCE_EXPLANATION)
        self.evidence_panel.fileRequested.connect(self._choose_evidence_file)
        evidence.add_widget(self.evidence_panel)

    def read_settings(self) -> dict:
        return {
            "half_life_context": self.half_life.currentText(),
            "origin": self.origin_box.currentText(),
            "recipient": self.host_selector.recipient(),
            "goal": self.goal_box.currentText(),
            "require_native_glycosylation": self.glycosylation.isChecked(),
            "coding_dna": self.linked_cds.toPlainText().strip(),
            "genetic_code": int(self.link_code.value()),
            "upstream_5": self.upstream.toPlainText().strip(),
            "evidence": self.evidence_panel.packages(),
            "protein": self.protein,
        }

    # -- the input ---------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        self._resolve_protein()

    def _resolve_protein(self) -> None:
        """A protein item is used as it is; a nucleotide item is translated, as on the web."""
        document = self.document
        nucleotide = document is not None and document.molecule_type in {
            MoleculeType.DNA,
            MoleculeType.RNA,
        }
        self.translation_group.setVisible(bool(nucleotide))
        if document is None:
            self.protein = None
        elif document.molecule_type is MoleculeType.PROTEIN:
            self.protein = document
        elif not nucleotide:
            self.protein = None
            self.notice.fail("This tool reads a protein, DNA or RNA record.")
        else:
            self.protein = self._translate(document)
        self._show_protein()
        self._update_ready()

    def _cds_features(self, document) -> list[dict]:
        return [
            feature
            for feature in document.features
            if str(feature.get("type", "")).casefold() == "cds"
        ]

    def _translate(self, document) -> SequenceDocument | None:
        features = self._cds_features(document)
        if self.cds_box.count() != len(features) + 1:
            self.cds_box.blockSignals(True)
            self.cds_box.clear()
            self.cds_box.addItem(WHOLE_RECORD)
            for index, feature in enumerate(features, start=1):
                self.cds_box.addItem(f"CDS {index}: {feature.get('label') or feature.get('type')}")
            self.cds_box.setCurrentIndex(1 if features else 0)
            self.cds_box.blockSignals(False)
        chosen = self.cds_box.currentIndex()
        try:
            if chosen <= 0:
                coding = document.sequence.replace("U", "T")
                if len(coding) % 3:
                    raise ValueError(
                        "Whole-record CDS has incomplete codons; select a CDS annotation or a "
                        "complete coding sequence."
                    )
                candidate = {"sequence": coding}
                code = int(self.input_code.value())
            else:
                candidate = annotated_cds(document.sequence, features[chosen - 1])
                code = None
            protein, validation = translate_annotated_cds(candidate, genetic_code=code)
        except (ValueError, KeyError, TypeError) as exc:
            self.notice.fail(str(exc))
            self.translation_note.setText("")
            return None
        notes = [
            f"Translation table {validation['genetic_code']} · {validation['translation_check']}"
        ]
        if validation.get("pseudo"):
            notes.append(
                "Imported annotation marks this CDS as a pseudogene; expression suitability is "
                "unverified."
            )
        if validation.get("partial"):
            notes.append(
                "Partial CDS boundaries are retained; select a complete product before expression "
                "design."
            )
        self.translation_note.setText("\n".join(notes))
        return SequenceDocument(
            document.name + "_protein",
            protein,
            MoleculeType.PROTEIN,
            record_id=document.record_id + ":" + fingerprint(candidate, code)[:12],
            source=SourceProvenance(
                "protein_tab_cds_translation",
                metadata={"source_record_id": document.record_id},
            ),
            annotations={
                "coding_dna": validation["coding_dna"],
                "genetic_code": validation["genetic_code"],
                "display_identity": sequence_metadata(document),
                "translation_validation": validation,
                "source_coordinates_0b": candidate.get("source_coordinates_0b", []),
            },
        )

    def _segments(self) -> list[tuple[int, int]]:
        """Stretches between internal stop symbols, as the web page offers them."""
        if self.protein is None or "*" not in self.protein.sequence.removesuffix("*"):
            return []
        return [(m.start(), m.end()) for m in re.finditer(r"[^*]+", self.protein.sequence)]

    def _show_protein(self) -> None:
        segments = self._segments()
        self.protein_group.set_row_visible(self.product_box, bool(segments))
        if segments and self.product_box.count() != len(segments) + 1:
            self.product_box.blockSignals(True)
            self.product_box.clear()
            self.product_box.addItem("Select a product before analysis", -1)
            for index, (start, end) in enumerate(segments):
                self.product_box.addItem(f"Residues {start + 1}–{end}", index)
            self.product_box.blockSignals(False)
        if self.protein is None:
            self.protein_metrics.show_metrics([])
            self.protein_box.set_sequence("")
            self._say_product("")
            return
        sequence = self.protein.sequence
        self.protein_metrics.show_metrics(
            [
                ("Sequence name", self.protein.name),
                ("Amino acids", f"{len(sequence.replace('*', '')):,}"),
                ("Stop symbols (*)", f"{sequence.count('*'):,}"),
            ]
        )
        self.protein_box.set_sequence(sequence)
        if self.protein.source.method == "translate_selected_frame":
            self.notice.inform(
                "The complete selected-frame protein sequence was transferred from Translate. "
                "No protein properties have been calculated yet."
            )
        if segments:
            self._say_product(
                "Only one terminal stop can be excluded; internal stops require selection of an "
                "uninterrupted protein product."
            )
        else:
            self._say_product("")

    def _say_product(self, text: str) -> None:
        """Say this under the product chooser, and take no room when silent."""

        self.product_note.setText(text)
        self.product_note.setVisible(bool(text))

    def _choose_product(self) -> None:
        index = self.product_box.currentData()
        segments = self._segments()
        if index is None or index < 0 or not segments:
            self._update_ready()
            return
        start, end = segments[index]
        whole = self.protein
        product = deepcopy(whole)
        product.sequence = whole.sequence[start:end]
        product.record_id = f"{whole.record_id}:{start}:{end}"
        coding = whole.annotations.get("coding_dna", "")
        if coding:
            product.annotations["coding_dna"] = coding[start * 3 : end * 3]
        product.annotations["source_protein_interval_0b"] = [start, end]
        self.protein = product
        self._say_product(
            f"Explicit product selection: original residues {start + 1}–{end}. Analysis "
            "coordinates restart at 1 for this selected product."
        )
        self.protein_box.set_sequence(product.sequence)
        self._update_ready()

    def _choose_evidence_file(self, which: str) -> None:
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            extensions=self.evidence_panel.wanted_extensions(which),
            title="Choose the result file",
            parent=self,
        )
        self._evidence_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            record = self.store.index.get(dialog.chosen_id)
            data = self.store.item_path(record.rel_path).read_bytes()
            self.evidence_panel.set_file(which, record.name, data)

        dialog.finished.connect(chosen)
        dialog.open()

    def _update_ready(self) -> None:
        if self.protein is None or not self.protein.sequence:
            self.run_bar.set_ready(False, "Load a protein, or a CDS to translate.")
            return
        if self._segments() and (self.product_box.currentData() or -1) < 0:
            self.run_bar.set_ready(False, "Select an uninterrupted protein product first.")
            return
        if self.host_selector.recipient().get("status") != "resolved":
            self.run_bar.set_ready(False, "Resolve the expression host first.")
            return
        self.evidence_panel.set_sequence(self.protein.sequence)
        self.run_bar.set_ready(True, "")

    # -- running -----------------------------------------------------------

    def running_text(self) -> str:
        return "Calculating properties and the expression profile…"

    def run(self, _document, settings):
        protein = settings["protein"]
        origin = settings["origin"]
        source_domain = self.biological_domain
        if origin != "Unknown":
            if origin in ORIGINS["eukaryotic"]:
                source_domain = "eukaryotic"
            elif origin in ORIGINS["prokaryotic"]:
                source_domain = "prokaryotic"
        recipient = settings["recipient"]
        with guarded_operation("protein_expression", protein.length):
            properties = calculate_protein_properties(
                protein.sequence, half_life_context=settings["half_life_context"]
            )
            profile = analyze_expression_hosts(
                protein.sequence,
                domain=source_domain,
                origin=origin,
                host=recipient["name"],
                goal=settings["goal"],
                require_native_glycosylation=settings["require_native_glycosylation"],
                evidence=settings["evidence"],
                recipient=recipient,
            )
            if settings["coding_dna"]:
                profile["dna_analysis"] = analyze_coding_dna(
                    profile["sequence"],
                    settings["coding_dna"],
                    genetic_code=settings["genetic_code"],
                    domain=recipient["system"],
                    upstream_5=settings["upstream_5"],
                    regions=profile["regions"],
                )
            profile["input_name"] = protein.name
            profile["input_identity"] = sequence_metadata(protein)
        return {"properties": properties, "profile": profile, "protein": protein}

    # -- results -----------------------------------------------------------

    def show_results(self, result) -> None:
        properties = result["properties"]
        profile = result["profile"]
        protein = result["protein"]

        self._section = None
        self._heading("Protein physicochemical analysis")
        status = QLabel(f"Status: {properties['status']}")
        status.setObjectName("muted")
        self.add_result_widget(status)
        for symbol in properties.get("unknown_symbols", []):
            self.notice.warn(f"Ambiguous or unsupported amino-acid symbol: {symbol}")
        self.properties_table = ResultTable()
        self.add_result_widget(self.properties_table)
        self.properties_table.show_rows(property_rows(properties))

        self.composition_table = ResultTable()
        self.add_result_section("Amino-acid composition", self.composition_table)
        self.composition_table.show_rows(properties["amino_acid_composition"])
        if atomic_rows(properties):
            self.atomic_table = ResultTable()
            self.add_result_section("Atomic composition", self.atomic_table)
            self.atomic_table.show_rows(atomic_rows(properties))

        self._notes(properties)
        self._solubility(protein.sequence)
        self._aggregation(protein.sequence)
        self._expression_results(profile)

        self._section = None
        self.add_save_button(
            "Save protein sequence analysis report as PDF to library",
            lambda: ToolOutput(
                data=protein_analysis_pdf(protein.name, protein.sequence, properties),
                file_name=f"{protein.name}_protein_analysis.pdf",
                mime="application/pdf",
            ),
        )

    def _open_section(self, title: str, *, shown: bool = False) -> QWidget:
        """Start a tickable part of the results; what follows goes inside it."""
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(10)
        self.add_result_section(title, body, shown=shown)
        return body

    def add_result_widget(self, widget: QWidget) -> QWidget:
        """Inside an open section, add to it; otherwise add to the results area."""
        section = getattr(self, "_section", None)
        if section is not None:
            section.layout().addWidget(widget)
            return widget
        return super().add_result_widget(widget)

    def _heading(self, text: str) -> QLabel:
        label = QLabel(text)
        label.setStyleSheet("font-size: 13px; font-weight: 700;")
        return self.add_result_widget(label)

    def _labelled(self, text: str, widget):
        holder = QWidget()
        layout = QVBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        caption = QLabel(text)
        caption.setObjectName("muted")
        layout.addWidget(caption)
        layout.addWidget(widget)
        return holder

    def _notes(self, properties: dict) -> None:
        lines = [
            f"<b>{label.replace('_', ' ').title()}:</b> {value}"
            for label, value in (properties.get("assumptions") or {}).items()
        ]
        lines += [str(limitation) for limitation in properties.get("limitations", [])]
        if not lines:
            return
        notes = QLabel("<br>".join(f"&bull; {line}" for line in lines))
        notes.setObjectName("muted")
        notes.setWordWrap(True)
        notes.setTextFormat(Qt.TextFormat.RichText)
        self.add_result_widget(notes)

    def _solubility(self, sequence: str) -> None:
        """The published composition models, with their terms and their limits."""
        self._section = self._open_section("Solubility on overexpression in E. coli", shown=True)
        try:
            call = wilkinson_harrison(sequence)
        except ValueError as exc:
            note = QLabel(str(exc))
            note.setObjectName("muted")
            note.setWordWrap(True)
            self.add_result_widget(note)
            return
        verdict = QLabel(
            f"<b>{call.prediction}</b> &middot; canonical variable {call.canonical_variable:.2f} "
            f"against the discriminant {call.discriminant} "
            f"(margin {call.margin:+.2f}) &middot; revised Wilkinson\u2013Harrison model"
        )
        verdict.setWordWrap(True)
        self.add_result_widget(verdict)
        self.solubility_table = ResultTable()
        self.add_result_widget(self.solubility_table)
        self.solubility_table.show_rows(call.rows())

        try:
            index = solubility_weighted_index(sequence)
        except ValueError:
            index = None
        if index is not None:
            headline = QLabel(
                f"<b>Solubility-Weighted Index {index.index:.3f}</b> &middot; probability of "
                f"solubility {index.probability:.2f} (Bhandari et al. 2020)"
            )
            headline.setWordWrap(True)
            self.add_result_widget(headline)
            self.swi_table = ResultTable()
            self.add_result_widget(self.swi_table)
            self.swi_table.show_rows(index.rows())

        self.indicators_table = ResultTable()
        self.add_result_widget(
            self._labelled(
                "Composition measures that solubility models are built from", self.indicators_table
            )
        )
        self.indicators_table.show_rows(composition_indicators(sequence))

        notes = QLabel(
            "<br>".join(
                [f"&bull; {line}" for line in SOLUBILITY_LIMITATIONS]
                + [f"&bull; {line}" for line in SWI_LIMITATIONS]
                + [
                    (
                        "&bull; CloneOne does not reproduce Protein-Sol\u2019s own score: its "
                        "paper gives the feature list and the fitting procedure, not the feature "
                        "weights. Run Protein-Sol yourself and import its result as evidence to "
                        "record it here."
                    ),
                    (
                        "&bull; NetSolP (a protein language model) and SOLart (a structure-based "
                        "model) cannot be recomputed from their papers: they need trained model "
                        "files, and SOLart needs a 3D structure. Run them yourself and import "
                        "their results as evidence."
                    ),
                    "Sources: " + " ".join(SOLUBILITY_CITATIONS + SWI_CITATIONS),
                ]
            )
        )
        notes.setObjectName("muted")
        notes.setWordWrap(True)
        notes.setTextFormat(Qt.TextFormat.RichText)
        self.add_result_widget(notes)

    def _aggregation(self, sequence: str) -> None:
        """The AGGRESCAN profile: where the sequence looks aggregation-prone."""
        self._section = self._open_section("Aggregation profile (AGGRESCAN)")
        try:
            profile = aggrescan(sequence)
        except ValueError as exc:
            note = QLabel(str(exc))
            note.setObjectName("muted")
            note.setWordWrap(True)
            self.add_result_widget(note)
            return
        headline = QLabel(
            f"<b>{len(profile.hot_spots)} hot spot(s)</b> &middot; window {profile.window} "
            f"residues &middot; threshold {profile.threshold} &middot; a3v sequence average "
            f"{profile.a3v_sequence_average:.3f}"
        )
        headline.setWordWrap(True)
        self.add_result_widget(headline)

        self.aggregation_chart = LineChart()
        self.add_result_widget(
            self._labelled("Aggregation profile along the sequence (a4v)", self.aggregation_chart)
        )
        self.aggregation_chart.show_series(
            [(index + 1, value) for index, value in enumerate(profile.a4v)],
            x_label="Residue",
            y_label="a4v",
        )

        self.hot_spot_table = ResultTable(
            empty_text=(
                "No aggregation hot spot was found with AGGRESCAN's rule (5 or more residues "
                f"above {HOT_SPOT_THRESHOLD} with no proline). This is not proof that the protein "
                "stays soluble."
            )
        )
        self.add_result_widget(self.hot_spot_table)
        self.hot_spot_table.show_rows(profile.hot_spot_rows())

        self.aggregation_summary = ResultTable()
        self.add_result_widget(self._labelled("AGGRESCAN measures", self.aggregation_summary))
        self.aggregation_summary.show_rows(profile.summary_rows())

        notes = QLabel(
            "<br>".join(
                [f"&bull; {line}" for line in AGGREGATION_LIMITATIONS]
                + ["Sources: " + " ".join(AGGREGATION_CITATIONS)]
            )
        )
        notes.setObjectName("muted")
        notes.setWordWrap(True)
        notes.setTextFormat(Qt.TextFormat.RichText)
        self.add_result_widget(notes)

    def _expression_results(self, profile: dict) -> None:
        self._section = self._open_section("Identity, motifs and expression liabilities")
        interpretation = QLabel(profile.get("interpretation", ""))
        interpretation.setObjectName("muted")
        interpretation.setWordWrap(True)
        self.add_result_widget(interpretation)

        if profile.get("recipient_analysis"):
            findings = QLabel(
                f"<b>Findings for {profile['recipient']['name']}</b><br>"
                + "<br>".join(
                    f"&bull; {row['Finding']} {row['Action']}"
                    for row in profile["recipient_analysis"]
                )
            )
            findings.setWordWrap(True)
            self.add_result_widget(findings)

        regions = profile.get("regions") or []
        self.regions_table = ResultTable(
            empty_text=(
                "No region was flagged by the enabled screens. This is not a negative result from "
                "a comprehensive motif/topology model."
            )
        )
        self.add_result_widget(
            self._labelled("Protein regions and targeting candidates", self.regions_table)
        )
        self.regions_table.show_rows(
            [{k: v for k, v in row.items() if k not in {"start", "end"}} for row in regions]
        )
        self.region_box = SequenceBox()
        if regions:
            self.add_result_widget(self.region_box)
            self.regions_table.rowSelected.connect(lambda _row: self._show_region(profile))
            self.regions_table.select_row(0)

        self.localization_table = ResultTable()
        self.add_result_widget(self._labelled("Localization candidates", self.localization_table))
        self.localization_table.show_rows(profile.get("localization_candidates") or [])

        if profile.get("hydropathy"):
            self.hydropathy = LineChart()
            self.add_result_widget(self._labelled("Hydropathy along the sequence", self.hydropathy))
            self.hydropathy.show_series(
                [
                    (row["Residue"], row[next(k for k in row if k != "Residue")])
                    for row in profile["hydropathy"]
                ],
                x_label="Residue",
            )

        hosts = QLabel(
            "<b>Expression hosts to evaluate</b><br>"
            + ", ".join(profile.get("suggested_hosts") or [])
            + "<br><i>Rule-based priorities for an expression screen; no probability or guaranteed "
            "best host is inferred.</i>"
        )
        hosts.setWordWrap(True)
        self.add_result_widget(hosts)
        self.hosts_table = ResultTable()
        self.add_result_widget(self.hosts_table)
        self.hosts_table.show_rows(
            [
                {k: v for k, v in row.items() if k not in {"priority", "rule_ids"}}
                for row in profile.get("host_comparison") or []
            ]
        )

        folding = profile.get("folding_assessment") or {}
        self._heading("Folding and solubility risks")
        folding_label = QLabel(
            f"{folding.get('interpretation', '')}<br><i>Tertiary structure: "
            f"{folding.get('tertiary_structure_status', '')}</i>"
        )
        folding_label.setWordWrap(True)
        self.add_result_widget(folding_label)
        self.liabilities_table = ResultTable()
        self.add_result_widget(self.liabilities_table)
        self.liabilities_table.show_rows(profile.get("liabilities") or [])

    def _show_region(self, profile: dict) -> None:
        row = self.regions_table.selected_row()
        if row is None:
            return
        regions = profile.get("regions") or []
        chosen = next(
            (
                region
                for region in regions
                if region.get("Feature") == row.get("Feature")
                and region.get("Start (aa, 1-based)") == row.get("Start (aa, 1-based)")
            ),
            None,
        )
        if chosen is None:
            return
        sequence = profile["sequence"]
        self.region_box.set_sequence(sequence[chosen["start"] : chosen["end"]])
