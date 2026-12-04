"""Eukaryotic CDS & Transcript Analysis as a native screen.

Imported evidence and bounded predictions stay apart, and translation happens
only when the person asks for it, exactly as on the web page. The science is
``cloneone.services.eukaryotic_analysis``; this file only shows it.
"""

from __future__ import annotations

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QWidget,
)

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    FormGroup,
    ImageView,
    MetricRow,
    ResultTable,
    SequenceBox,
    plain_button,
)
from cloneone.security import guarded_operation
from cloneone.services.eukaryotic_analysis import (
    ANNOTATED_PROTEIN_INPUT_TYPE,
    ANNOTATION_UPLOAD_EXTENSIONS,
    EUKARYOTIC_HOST_PROFILES,
    EUKARYOTIC_INPUT_TYPES,
    TRANSCRIPT_ALIGNMENT_INPUT_TYPE,
    annotation_rows,
    architecture_rows,
    candidate_by_id,
    cds_candidate_rows,
    document_with_annotation_text,
    eukaryotic_sequence_csv,
    final_peptide_products,
    gene_model_png,
    inspect_eukaryotic_sequence,
    joined_exon_fasta,
    peptide_product_rows,
    peptide_products_fasta,
    polyadenylation_rows,
    processing_rows,
    protein_fasta,
    splice_model_rows,
    translate_eukaryotic_candidate,
    ucsc_browser_url,
)

GENETIC_CODE_OPTIONS = {
    "Standard nuclear code (NCBI table 1)": 1,
    "Vertebrate mitochondrial code (NCBI table 2)": 2,
    "Yeast mitochondrial code (NCBI table 3)": 3,
    "Mold/protozoan mitochondrial code (NCBI table 4)": 4,
    "Invertebrate mitochondrial code (NCBI table 5)": 5,
    "Alternative yeast nuclear code (NCBI table 12)": 12,
}

METHOD = (
    "<b>Evidence and calculation notes</b><br>"
    "&bull; Imported exon/CDS locations are joined in annotated biological order.<br>"
    "&bull; Raw FASTA models use a bounded canonical splice-site/ORF heuristic and remain "
    "hypotheses; robust genome annotation normally uses species models plus transcript or "
    "protein evidence.<br>"
    "&bull; Imported processing features can define mature peptide boundaries, whereas residue "
    "PTMs and bonds do not rewrite the primary amino-acid sequence.<br>"
    "&bull; Translation never happens on its own: a model has to be chosen and the button "
    "pressed."
)
RAW_NOTE = (
    "CloneOne will nominate a bounded list of ORF-compatible GT-AG splice models on both "
    "strands. These are heuristic exon/intron candidates—not confirmed genes or isoforms—and "
    "require transcript/protein evidence before experimental use."
)
PROTEIN_NOTE = (
    "GenPept protein coordinates can define processing/PTM features and mature peptide "
    "products, but cannot reconstruct genomic introns without a nucleotide annotation."
)
PROTEIN_INPUT_NOTE = (
    "Protein input detected. CloneOne will use the annotated protein/GenPept interpretation "
    "for this run."
)
NO_TRANSLATION = (
    "Translation is unavailable because no user-declared, imported or bounded raw-sequence CDS "
    "model is available in this analysis."
)
ALREADY_PROTEIN = (
    "The selected protein record is already translated. CloneOne therefore reports its imported "
    "processing/PTM features and peptide products without translating it again."
)
UCSC_NOTE = "This creates a coordinate-only link; no sequence or annotation is sent to UCSC."


class EukaryoticSequenceScreen(ToolScreen):
    route = "eukaryotic-sequence-analysis"
    title = "Eukaryotic CDS & Transcript Analysis"
    description = (
        "Inspect raw or annotated eukaryotic genomic DNA, joined exon models, transcripts, CDSs "
        "and GenPept protein annotations. Imported evidence and bounded predictions remain "
        "separate, and translation always requires a selected model and a manual click."
    )
    run_label = "Analyze eukaryotic sequence"
    method_text = METHOD

    def __init__(self, store, item_id=None, parent=None):
        self.transcript_document: SequenceDocument | None = None
        self.annotation_text: str = ""
        self.annotation_name: str = ""
        self.analysis_document: SequenceDocument | None = None
        self.protein: SequenceDocument | None = None
        self.generated_products: list[dict] = []
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Eukaryotic context")
        self.host_box = QComboBox()
        for name in EUKARYOTIC_HOST_PROFILES:
            self.host_box.addItem(name, name)
        self.host_box.currentIndexChanged.connect(lambda _index: self._show_profile())
        group.add_row("Eukaryotic host profile", self.host_box)
        self.profile_note = QLabel("")
        self.profile_note.setObjectName("muted")
        self.profile_note.setWordWrap(True)
        group.add_widget(self.profile_note)

        self.input_type_box = QComboBox()
        for name in EUKARYOTIC_INPUT_TYPES:
            self.input_type_box.addItem(name, name)
        self.input_type_box.currentIndexChanged.connect(lambda _index: self._follow_input_type())
        group.add_row("Input interpretation", self.input_type_box)

        self.code_box = QComboBox()
        for label, table_id in GENETIC_CODE_OPTIONS.items():
            self.code_box.addItem(label, table_id)
        group.add_row("Genetic code", self.code_box)

        self.input_note = QLabel("")
        self.input_note.setObjectName("muted")
        self.input_note.setWordWrap(True)
        group.add_widget(self.input_note)

        self.transcript_group = FormGroup("3  Transcript/cDNA evidence")
        self._settings_layout.addWidget(self.transcript_group)
        self.transcript_label = QLabel("No transcript chosen.")
        self.transcript_label.setWordWrap(True)
        self.transcript_group.add_widget(self.transcript_label)
        self.transcript_group.add_widget(
            self._button_row(
                ("Choose transcript from library…", self._choose_transcript),
                ("Clear", self._clear_transcript),
            )
        )

        self.annotation_group = FormGroup("3  Optional exon/transcript annotation")
        self._settings_layout.addWidget(self.annotation_group)
        self.seqid_field = QLineEdit()
        self.seqid_field.setPlaceholderText("Required for multiple contigs or genePred")
        self.annotation_group.add_row("Annotation contig identifier", self.seqid_field)
        self.annotation_label = QLabel("No annotation file chosen.")
        self.annotation_label.setWordWrap(True)
        self.annotation_group.add_widget(self.annotation_label)
        self.annotation_group.add_widget(
            self._button_row(
                ("Choose GFF3, GTF or BED12 file…", self._choose_annotation),
                ("Clear", self._clear_annotation),
            )
        )
        self._show_profile()
        self._follow_input_type()

    @staticmethod
    def _button_row(*buttons) -> QWidget:
        holder = QWidget()
        row = QHBoxLayout(holder)
        row.setContentsMargins(0, 0, 0, 0)
        for label, slot in buttons:
            button = plain_button(label)
            button.clicked.connect(slot)
            row.addWidget(button)
        row.addStretch(1)
        return holder

    def _show_profile(self) -> None:
        profile = EUKARYOTIC_HOST_PROFILES[self.host_profile()]
        self.profile_note.setText(str(profile.get("description") or ""))

    def _follow_input_type(self) -> None:
        """Only the evidence the chosen interpretation can use is offered."""

        input_type = self.input_type()
        self.transcript_group.setVisible(input_type == TRANSCRIPT_ALIGNMENT_INPUT_TYPE)
        self.annotation_group.setVisible(input_type == "Annotated genomic DNA")
        if input_type == "Unannotated genomic DNA":
            self.input_note.setText(RAW_NOTE)
        elif input_type == ANNOTATED_PROTEIN_INPUT_TYPE:
            self.input_note.setText(PROTEIN_NOTE)
        else:
            self.input_note.setText("")
        self._update_ready()

    def host_profile(self) -> str:
        return str(self.host_box.currentData())

    def input_type(self) -> str:
        return str(self.input_type_box.currentData())

    def genetic_code(self) -> int:
        return int(self.code_box.currentData())

    def effective_input_type(self) -> str:
        """A protein record is read as an annotated protein, whatever is chosen."""

        if self.document is not None and self.document.molecule_type is MoleculeType.PROTEIN:
            return ANNOTATED_PROTEIN_INPUT_TYPE
        return self.input_type()

    # -- the evidence files ------------------------------------------------

    def _choose_transcript(self) -> None:
        from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS, read_item
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            extensions=SEQUENCE_EXTENSIONS,
            title="Choose a transcript or cDNA",
            parent=self,
        )
        self._transcript_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            record = self.store.index.get(dialog.chosen_id)
            content = read_item(self.store.root / record.rel_path)
            if content.error or not content.documents:
                self.notice.fail(content.error or "That item holds no sequence record.")
                return
            self.set_transcript(content.documents[0])

        dialog.finished.connect(chosen)
        dialog.open()

    def set_transcript(self, document: SequenceDocument) -> None:
        self.transcript_document = document
        self.transcript_label.setText(f"{document.name} · {document.length:,} nt")
        self._update_ready()

    def _clear_transcript(self) -> None:
        self.transcript_document = None
        self.transcript_label.setText("No transcript chosen.")
        self._update_ready()

    def _choose_annotation(self) -> None:
        from PySide6.QtWidgets import QFileDialog

        patterns = " ".join(f"*.{suffix}" for suffix in ANNOTATION_UPLOAD_EXTENSIONS)
        path, _filter = QFileDialog.getOpenFileName(
            self, "Choose an annotation file", "", f"Annotation files ({patterns})"
        )
        if not path:
            return
        self.set_annotation_file(path)

    def set_annotation_file(self, path) -> None:
        from pathlib import Path

        chosen = Path(path)
        self.annotation_text = chosen.read_text(encoding="utf-8", errors="replace")
        self.annotation_name = chosen.name
        self.annotation_label.setText(f"{chosen.name} · {len(self.annotation_text):,} characters")
        self._update_ready()

    def _clear_annotation(self) -> None:
        self.annotation_text = ""
        self.annotation_name = ""
        self.annotation_label.setText("No annotation file chosen.")
        self._update_ready()

    # -- the input ---------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is MoleculeType.PROTEIN:
            self.notice.inform(PROTEIN_INPUT_NOTE)
        self._update_ready()

    def _update_ready(self) -> None:
        if self.document is None:
            return
        if self.document.molecule_type not in {
            MoleculeType.DNA,
            MoleculeType.RNA,
            MoleculeType.PROTEIN,
        }:
            self.run_bar.set_ready(False, "This tool reads DNA, RNA or protein records.")
            return
        if (
            self.effective_input_type() == TRANSCRIPT_ALIGNMENT_INPUT_TYPE
            and self.transcript_document is None
        ):
            self.run_bar.set_ready(False, "Choose the transcript or cDNA to align first.")
            return
        self.run_bar.set_ready(True, "")

    # -- running -----------------------------------------------------------

    def read_settings(self) -> dict:
        return {
            "input_type": self.effective_input_type(),
            "host_profile": self.host_profile(),
            "genetic_code": self.genetic_code(),
            "transcript_document": self.transcript_document,
        }

    def running_text(self) -> str:
        return "Reading exon models, CDS candidates and imported annotations…"

    def run(self, document, settings):
        if self.annotation_text and settings["input_type"] == "Annotated genomic DNA":
            document = document_with_annotation_text(
                document,
                self.annotation_text,
                filename=self.annotation_name,
                seqid=self.seqid_field.text().strip(),
            )
        self.analysis_document = document
        with guarded_operation("eukaryotic_sequence", document.length):
            return inspect_eukaryotic_sequence(document, **settings)

    # -- results -----------------------------------------------------------

    def show_results(self, envelope) -> None:
        self.protein = None
        self.generated_products = []
        # Offered only while a joinable model is selected; see _follow_joined_exons.
        self._joined_exon_button = None
        document = self.analysis_document or self.document
        summary = envelope.results["summary"]
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(
            [
                ("Length", f"{int(summary['sequence_length']):,} {summary['length_unit']}"),
                ("Splice models", str(summary["splice_model_count"])),
                ("Exons", str(summary["exon_count"])),
                ("Introns", str(summary["intron_count"])),
            ]
        )
        counts = QLabel(
            f"Imported features: {summary['annotation_count']} · "
            f"CDS/ORF candidates: {summary['cds_candidate_count']} · "
            f"Processing/PTM annotations: {summary['processing_annotation_count']} · "
            f"Poly(A) motifs: {summary['polyadenylation_motif_count']}"
        )
        counts.setObjectName("muted")
        counts.setWordWrap(True)
        self.add_result_widget(counts)
        for warning in envelope.warnings:
            self.notice.warn(warning)

        splice_models = envelope.results.get("splice_models", [])
        candidates = envelope.results.get("cds_candidates", [])
        source_products = envelope.results.get("final_peptide_products", [])
        # Exactly one section opens with the screen: the main answer for this input.
        main = (
            "Exon and intron models"
            if splice_models
            else "Joined CDS/ORF candidates"
            if candidates
            else "Imported protein and final peptide/product list"
            if source_products
            else "Coordinate-assigned imported annotations"
        )

        if envelope.results.get("annotations"):
            self.annotation_table = ResultTable()
            self._section("Coordinate-assigned imported annotations", self.annotation_table, main)
            self.annotation_table.show_rows(annotation_rows(envelope))

        if splice_models:
            self.model_table = ResultTable()
            self._section("Exon and intron models", self.model_table, main)
            self.model_table.show_rows(splice_model_rows(splice_models))

            self.architecture_table = ResultTable()
            self._section("Complete exon and intron coordinate list", self.architecture_table, main)
            self.architecture_table.show_rows(architecture_rows(splice_models))

            self.model_image = ImageView()
            self._section("Whole-locus gene model", self.model_image, main)
            self.model_image.show_png(self._gene_model_png(envelope))

            isoforms = envelope.results.get("isoform_comparison", [])
            if isoforms:
                self.isoform_table = ResultTable()
                self._section("Isoform comparison", self.isoform_table, main)
                self.isoform_table.show_rows(isoforms)

        if candidates:
            self.candidate_table = ResultTable()
            self._section("Joined CDS/ORF candidates", self.candidate_table, main)
            self.candidate_table.show_rows(cds_candidate_rows(candidates))

        if envelope.results.get("processing_annotations"):
            self.processing_table = ResultTable()
            self._section(
                "Imported protein processing and PTM annotations", self.processing_table, main
            )
            self.processing_table.show_rows(
                processing_rows(envelope.results["processing_annotations"])
            )

        if source_products:
            self.product_table = ResultTable()
            self._section(
                "Imported protein and final peptide/product list", self.product_table, main
            )
            self.product_table.show_rows(peptide_product_rows(source_products))
            self.imported_product_box = QComboBox()
            for item in source_products:
                self.imported_product_box.addItem(
                    f"{item['name']} · {item['length_aa']} aa", item["product_id"]
                )
            self.imported_product_box.currentIndexChanged.connect(
                lambda _index: self._show_imported_product()
            )
            self.add_result_widget(self.imported_product_box)
            self.imported_product_sequence = SequenceBox()
            self.add_result_widget(self.imported_product_sequence)
            self._show_imported_product()

        if envelope.results.get("polyadenylation_candidates"):
            self.polyadenylation_table = ResultTable()
            self._section("Polyadenylation motif candidates", self.polyadenylation_table, main)
            self.polyadenylation_table.show_rows(polyadenylation_rows(envelope))

        self._build_translation(envelope, candidates, document)
        self._build_ucsc(document)
        self.method_box.setText(METHOD + self._reference_lines(envelope))
        self._build_saves(envelope, splice_models, source_products, document)

    def _section(self, title: str, widget, main: str) -> QWidget:
        return self.add_result_section(title, widget, shown=title == main)

    def _gene_model_png(self, envelope) -> bytes:
        document = self.analysis_document or self.document
        return gene_model_png(
            envelope.results.get("splice_models", []),
            sequence_length=document.length,
            title=f"{document.name} gene models",
        )

    def _show_imported_product(self) -> None:
        wanted = self.imported_product_box.currentData()
        product = next(
            (
                item
                for item in self.result.results.get("final_peptide_products", [])
                if item["product_id"] == wanted
            ),
            None,
        )
        self.imported_product_sequence.set_sequence(str((product or {}).get("sequence") or ""))

    # -- the translation step ----------------------------------------------

    def _build_translation(self, envelope, candidates, document) -> None:
        if document.molecule_type is MoleculeType.PROTEIN:
            self.notice.inform(ALREADY_PROTEIN)
            return
        if not candidates:
            self.notice.inform(NO_TRANSLATION)
            return
        group = FormGroup("4  Translate selected CDS")
        self.add_result_widget(group)
        self.candidate_box = QComboBox()
        for item in candidates:
            self.candidate_box.addItem(
                f"{item['label']} · {item['ui_start']}–{item['ui_end']} · {item['length_nt']} nt",
                item["candidate_id"],
            )
        self.candidate_box.currentIndexChanged.connect(lambda _index: self._show_candidate())
        group.add_row("CDS candidate", self.candidate_box)
        self.candidate_note = QLabel("")
        self.candidate_note.setObjectName("muted")
        self.candidate_note.setWordWrap(True)
        group.add_widget(self.candidate_note)
        self.candidate_sequence = SequenceBox(block=10, per_line=80)
        group.add_widget(self.candidate_sequence)
        self.translate_button = QPushButton("Translate selected CDS")
        self.translate_button.setObjectName("primary")
        self.translate_button.clicked.connect(self._translate)
        group.add_widget(self.translate_button)
        self.protein_box = SequenceBox()
        self.protein_caption = QLabel("")
        self.protein_caption.setObjectName("muted")
        self.protein_caption.setWordWrap(True)
        group.add_widget(self.protein_caption)
        group.add_widget(self.protein_box)
        self.protein_caption.hide()
        self.protein_box.hide()
        self.product_rows_table = ResultTable()
        self.product_rows_holder = self.add_result_section(
            "Final peptide/product list", self.product_rows_table
        )
        self.product_rows_holder.hide()
        self.section_tick("Final peptide/product list").hide()
        self.handoff_row = self._button_row(
            ("Open this protein in Protein Sequence Analysis", self._to_protein_analysis),
            ("Open it in Protein Targeting & Secretion", self._to_targeting),
        )
        self.add_result_widget(self.handoff_row)
        self.handoff_row.hide()
        self._show_candidate()

    def selected_candidate(self) -> dict | None:
        if self.result is None or not hasattr(self, "candidate_box"):
            return None
        return candidate_by_id(self.result, str(self.candidate_box.currentData()))

    def _show_candidate(self) -> None:
        candidate = self.selected_candidate()
        if candidate is None:
            return
        exons = list(candidate.get("exons") or [])
        introns = list(candidate.get("introns") or [])
        joined = len(exons) > 1
        self.translate_button.setText(
            "Translate selected joined CDS" if joined else "Translate selected CDS"
        )
        note = (
            f"{candidate['label']} · {candidate['ui_start']}–{candidate['ui_end']} · "
            f"{candidate.get('coordinate_scope', 'input coordinates')} · shown 5′ to 3′ in the "
            "selected coding orientation."
        )
        if joined:
            note += (
                f" {len(exons)} exon segments were joined in model order; "
                f"{len(introns)} intervening region(s) were excluded."
            )
        self.candidate_note.setText(note + " Translation begins only after the button is clicked.")
        self.candidate_sequence.set_sequence(str(candidate.get("sequence") or ""))
        self._follow_joined_exons()
        self._hide_protein()

    def _follow_joined_exons(self) -> None:
        """Offer the joined-exon FASTA only while a multi-exon model is selected.

        The export joins a model's exons, so a single-exon model has nothing to
        join: the button would fail if it were offered there. It is built once in
        ``_build_saves`` and hidden here, which also runs before that build.
        """

        button = getattr(self, "_joined_exon_button", None)
        if button is None:
            return
        candidate = self.selected_candidate()
        button.setVisible(bool(candidate) and len(candidate.get("exons") or []) > 1)

    def _hide_protein(self) -> None:
        self.protein = None
        self.generated_products = []
        self.protein_caption.hide()
        self.protein_box.hide()
        self.product_rows_holder.hide()
        self.section_tick("Final peptide/product list").hide()
        self.section_tick("Final peptide/product list").setChecked(False)
        self.handoff_row.hide()

    def _translate(self) -> None:
        candidate = self.selected_candidate()
        document = self.analysis_document or self.document
        if candidate is None or document is None:
            return
        try:
            protein = translate_eukaryotic_candidate(
                document,
                candidate,
                genetic_code=None if candidate.get("translation_table") else self.genetic_code(),
            )
        except Exception as exc:  # noqa: BLE001 - a scientific refusal belongs on the screen
            self.notice.fail(str(exc))
            return
        self.protein = protein
        self.protein_caption.setText(
            f"{protein.name} · {protein.length:,} amino-acid symbols · * = stop"
        )
        self.protein_box.set_sequence(protein.sequence)
        self.protein_caption.show()
        self.protein_box.show()
        self.generated_products = final_peptide_products(
            document,
            translated_protein=protein,
            candidate=candidate,
            genetic_code=self.genetic_code(),
        )
        self.product_rows_table.show_rows(peptide_product_rows(self.generated_products))
        self.section_tick("Final peptide/product list").show()
        self.section_tick("Final peptide/product list").setChecked(True)
        self.handoff_row.show()
        if "Save generated protein as FASTA to library" not in self._save_buttons:
            self.add_save_button(
                "Save generated protein as FASTA to library",
                lambda: ToolOutput(
                    data=protein_fasta(self.protein).encode("utf-8"),
                    file_name=f"{self.protein.name}.faa",
                    mime="text/plain",
                ),
            )
        if (
            len(self.generated_products) > 1
            and "Save all generated peptide products as FASTA to library" not in self._save_buttons
        ):
            self.add_save_button(
                "Save all generated peptide products as FASTA to library",
                lambda: ToolOutput(
                    data=peptide_products_fasta(self.generated_products).encode("utf-8"),
                    file_name=f"{self.document.name}_generated_peptide_products.faa",
                    mime="text/plain",
                ),
            )

    def _to_protein_analysis(self) -> None:
        self._hand_off("protein-analysis")

    def _to_targeting(self) -> None:
        self._hand_off("protein-targeting")

    def _hand_off(self, route: str) -> None:
        if self.protein is None:
            return
        self.handoffRequested.emit(
            route, {"item_id": self.item_id, "protein": self.protein, "route": route}
        )

    # -- the UCSC link -----------------------------------------------------

    def _build_ucsc(self, document) -> None:
        group = FormGroup("Optional UCSC Genome Browser context")
        note = QLabel(UCSC_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        group.add_widget(note)
        self.assembly_field = QLineEdit("hg38")
        group.add_row("Assembly", self.assembly_field)
        self.chromosome_field = QLineEdit("chr1")
        group.add_row("Chromosome/accession", self.chromosome_field)
        self.locus_start = QSpinBox()
        self.locus_start.setRange(1, max(1, document.length))
        self.locus_start.setValue(1)
        group.add_row("Start (1-based)", self.locus_start)
        self.locus_end = QSpinBox()
        self.locus_end.setRange(1, max(1, document.length))
        self.locus_end.setValue(max(1, document.length))
        group.add_row("End (1-based)", self.locus_end)
        self.ucsc_button = QPushButton("Open coordinates in UCSC Genome Browser")
        self.ucsc_button.clicked.connect(self._open_ucsc)
        group.add_widget(self.ucsc_button)
        self.add_result_section("UCSC Genome Browser link", group)

    def ucsc_url(self) -> str:
        return ucsc_browser_url(
            assembly=self.assembly_field.text().strip(),
            chromosome=self.chromosome_field.text().strip(),
            start=self.locus_start.value(),
            end=self.locus_end.value(),
        )

    def _open_ucsc(self) -> None:
        try:
            url = self.ucsc_url()
        except ValueError as exc:
            self.notice.warn(str(exc))
            return
        QDesktopServices.openUrl(QUrl(url))

    # -- saving ------------------------------------------------------------

    def _build_saves(self, envelope, splice_models, source_products, document) -> None:
        self.add_save_button(
            "Save sequence analysis as CSV to library",
            lambda: ToolOutput(
                data=eukaryotic_sequence_csv(self.result).encode("utf-8"),
                file_name=f"{document.name}_eukaryotic_analysis.csv",
                mime="text/csv",
            ),
        )
        candidates = envelope.results.get("cds_candidates", [])
        # A joined-exon FASTA only exists for a model with more than one exon, so the
        # button is built only when some candidate has one and is shown only while
        # such a candidate is selected.
        joinable = any(len(item.get("exons") or []) > 1 for item in candidates)
        if joinable and document.molecule_type is not MoleculeType.PROTEIN:
            self._joined_exon_button = self.add_save_button(
                "Save joined exon sequence as FASTA to library",
                lambda: ToolOutput(
                    data=joined_exon_fasta(
                        self.analysis_document or self.document, self.selected_candidate()
                    ).encode("utf-8"),
                    file_name=f"{document.name}_joined_exons.fna",
                    mime="text/plain",
                ),
            )
            self._follow_joined_exons()
        extracted = [
            item for item in source_products if item.get("product_id") != "imported-protein"
        ]
        if extracted:
            self.add_save_button(
                "Save annotated peptide products as FASTA to library",
                lambda: ToolOutput(
                    data=peptide_products_fasta(extracted).encode("utf-8"),
                    file_name=f"{document.name}_annotated_peptides.faa",
                    mime="text/plain",
                ),
            )
        if splice_models:
            self.add_save_button(
                "Save gene model as PNG to library",
                lambda: ToolOutput(
                    data=self._gene_model_png(self.result),
                    file_name=f"{document.name}_gene_models.png",
                    mime="image/png",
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
