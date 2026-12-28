"""Final Construct Validation as a native panel.

The construct is reviewed, not recalculated: ``final_review_tools`` applies an
edit and remaps the annotations, ``cloneone.services.construct_validation``
reports the RNA checks, and ``visualization`` draws the map. The panel holds
the review state in its own widgets, so nothing is carried between tools.

It serves both cloning workflows. ``rna=True`` switches the RNA checks on, the
translation off, and keeps the RNA workflow's own annotation editor and final
map. The CDS workflow reads its construct in one movable, zoomable window —
bases above the amino acids they code for, opened on the inserted gene — and
takes its map from the cloning stage that drew it.
"""

from __future__ import annotations

from copy import deepcopy

from Bio.Data import CodonTable
from PySide6.QtCore import Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop import host
from cloneone.desktop.theme import COLOURS
from cloneone.desktop.tools.screen import ToolOutput
from cloneone.desktop.tools.sequence_track import MARGIN, SequenceTrackView
from cloneone.desktop.tools.widgets import (
    SECTION_HEADING_STYLE,
    FormGroup,
    ImageView,
    NoticeBar,
    ResultTable,
    SequenceBox,
)
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.final_review_tools import (
    FRAME_LABELS,
    apply_review_sequence,
    final_sequence_exports,
    goi_validation,
    merge_features,
    prepare_review_construct,
    review_identity,
    six_frame_translations,
)
from cloneone.legacy.restriction_tools import recognition_hits
from cloneone.services.cds_annotations import qualifier_values
from cloneone.services.construct_validation import (
    CHANGED_ANNOTATION_WARNING,
    EXPORT_NOTE,
    UNRESOLVED_WARNING,
    goi_validation_rows,
    review_candidate_features,
    review_feature_rows,
    review_feature_types,
    rna_review_details,
    wrapped_sequence,
)
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.frame_integrity import (
    check_frame_integrity,
    integrity_rows,
    ribosome_binding_site,
)

STALE_RNA = "DNA changed. Refresh RNA validation; previous RNA findings are hidden."
STALE_CDS = (
    "DNA or genetic code changed. Translation needs an update; the previous translation is hidden."
)
NOT_READY_RNA = (
    "Update RNA validation from the current edited DNA before generating or exporting the final "
    "construct."
)
NOT_READY_CDS = (
    "Update Translation from the current edited DNA before generating or exporting the final "
    "construct."
)
ACK_RNA = (
    "I have reviewed changed annotations and the RNA construct findings. Unmapped features will "
    "remain documented without assigned coordinates."
)
ACK_CDS = (
    "I have reviewed changed annotations and the reported GOI/frame findings. Unmapped features "
    "will remain documented without assigned coordinates."
)
NO_RNA_FEATURE = (
    "RNA coordinates are missing or ambiguous. Add an explicit RNA feature in Add Features."
)
NO_GOI = (
    "GOI identity/coordinates are missing or ambiguous. Select a known CDS or add an explicit "
    "feature in Add Features."
)
EDITOR_HELP = (
    "Complete DNA; insert, delete or replace bases. Whitespace is ignored. Initial wrapping: 60 "
    "bases per line. No bases are changed by choosing a restriction site."
)
TRACK_HELP = (
    f"The window opens on the inserted gene with {MARGIN} bases either side. Drag it to turn "
    "through the construct, scroll to move along it, Ctrl+scroll or the zoom slider to go from "
    "whole construct to single bases. Click a base to put the cursor there; typing a base inserts "
    "it and Backspace or Delete removes one. Bases and the amino acids they code for are read "
    "together, so a junction can be read directly. No base is changed by choosing a restriction "
    "site."
)
RNA_TRANSCRIPT_NOTE = (
    "RNA is extracted from current DNA and its mapped feature. Primary-transcript boundaries and "
    "mature processing remain separate checks."
)


class ConstructReviewPanel(QWidget):
    """Review, edit, annotate, map and export a finished construct."""

    saveRequested = Signal(object)

    def __init__(self, *, rna: bool = False, parent: QWidget | None = None):
        super().__init__(parent)
        self.rna = bool(rna)
        # Set when a host edits the bases somewhere better than here; see
        # use_external_editor.
        self._external_note = ""
        self.construct = None
        self.original = None
        self.history: list = []
        self.stale = False
        self.editor_error = ""
        self.translation_snapshot = ""
        self.six_frames: dict = {}
        self.map_artifacts: dict | None = None
        self.frame_anchor: int | None = None
        self.gene_sequence = ""
        self.integrity = None
        # The name the loaded construct came under. The illustration and the
        # exports are titled with it unless the person types another.
        self._default_name = ""
        # The RNA workflow reads its DNA in a text editor; the CDS workflow
        # reads it in the track view. Whatever a workflow does not use stays None.
        self.editor: QPlainTextEdit | None = None
        self.track: SequenceTrackView | None = None
        self.goi_name_field: QLineEdit | None = None
        self.features_table: ResultTable | None = None
        self.unresolved_table: ResultTable | None = None

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(12)
        self._build_annotation_group(layout)
        if self.rna:
            self._build_features_group(layout)
        self._build_map_group(layout)

    # -- loading a construct ----------------------------------------------

    def load(
        self,
        construct,
        *,
        circular: bool | None = None,
        frame_anchor: int | None = None,
        gene_sequence: str = "",
        name: str = "",
    ) -> None:
        """Take a finished construct in for review.

        ``frame_anchor`` is a base whose frame the construct is read in — what
        the cloning stage's reading-frame check found driving translation. The
        view then shows the amino acids the ribosome would read rather than the
        annotation's own frame.

        ``name`` is what the construct is called where it was loaded from —
        the name it was saved under. It titles the illustration and the
        exports when the construct carries no name of its own. A stage that
        has already named what it hands over, such as the annotation stage
        naming the corrected copy beside the original, keeps that name.
        """

        prepared = prepare_review_construct(construct)
        self.frame_anchor = None if frame_anchor is None else int(frame_anchor)
        self.gene_sequence = str(gene_sequence or "")
        self.integrity = None
        if circular is not None:
            prepared.metadata["topology"] = "circular" if circular else "linear"
        self.construct = prepared
        self.original = deepcopy(prepared)
        self.history = []
        self.editor_error = ""
        self.map_artifacts = None
        self._show_sequence(prepared, reopen=True)
        self._follow_opening_frame()
        self.topology_box.blockSignals(True)
        self.topology_box.setCurrentIndex(
            0 if prepared.metadata.get("topology") == "circular" else 1
        )
        self.topology_box.blockSignals(False)
        self._default_name = str(prepared.metadata.get("goi_name") or name or "").strip()
        self.name_field.blockSignals(True)
        self.name_field.setText(self._default_name)
        self.name_field.blockSignals(False)
        self.code_box.setCurrentIndex(max(0, self.code_box.findData(self._initial_code())))
        self._fill_candidates()
        # The review opens up to date with the DNA it was handed.
        self.refresh_translation()

    def _initial_code(self) -> int:
        coding = [
            feature
            for feature in self.construct.features
            if feature.get("cloneone_goi") or str(feature.get("type", "")).lower() == "cds"
        ]
        try:
            code = int((qualifier_values(coding[0], "transl_table") or [1])[0]) if coding else 1
        except (ValueError, TypeError):
            code = 1
        return code if code in CodonTable.unambiguous_dna_by_id else 1

    def _fill_candidates(self) -> None:
        candidates = review_candidate_features(self.construct, rna=self.rna)
        preferred = [f for f in candidates if f.get("cloneone_goi")]
        default = None
        if len(preferred) == 1:
            default = preferred[0]["review_id"]
        elif len(candidates) == 1:
            default = candidates[0]["review_id"]
        self.goi_box.blockSignals(True)
        self.goi_box.clear()
        self.goi_box.addItem("No GOI selected", None)
        for feature in candidates:
            self.goi_box.addItem(
                str(feature.get("label") or feature["review_id"]), feature["review_id"]
            )
        if default is not None:
            self.goi_box.setCurrentIndex(max(0, self.goi_box.findData(default)))
        self.goi_box.blockSignals(False)

    # -- the editor and the review ----------------------------------------

    def _build_annotation_group(self, layout) -> None:
        group = FormGroup("Manual Annotation")
        layout.addWidget(group)
        self.goi_box = QComboBox()
        self.goi_box.currentIndexChanged.connect(lambda _index: self.refresh())
        self.goi_row = group.add_row(
            "RNA annotation to validate" if self.rna else "GOI annotation to validate", self.goi_box
        )
        self.goi_label = group.label_for(self.goi_box)

        self.frame_box = QComboBox()
        for frame in FRAME_LABELS:
            self.frame_box.addItem(frame, frame)
        self.frame_box.currentIndexChanged.connect(lambda _index: self._frame_chosen())
        self.frame_row = group.add_row("Reading frame", self.frame_box)
        self.frame_label = group.label_for(self.frame_box)
        self.code_box = QComboBox()
        for code in sorted(CodonTable.unambiguous_dna_by_id):
            self.code_box.addItem(
                f"{code}: {CodonTable.unambiguous_dna_by_id[code].names[0]}", code
            )
        self.code_box.currentIndexChanged.connect(lambda _index: self._invalidate())
        self.code_row = group.add_row("Translation genetic code", self.code_box)
        self.code_label = group.label_for(self.code_box)
        for widget in (self.frame_row, self.frame_label, self.code_row, self.code_label):
            widget.setVisible(not self.rna)
        # The CDS review is the construct read in a frame, and nothing else is
        # chosen here: the genetic code follows the gene's own annotation, and
        # the annotation to validate is the gene that was cloned.
        for widget in (self.code_row, self.code_label):
            widget.setVisible(False)
        for widget in (self.goi_row, self.goi_label):
            widget.setVisible(self.rna)

        self.enzyme_list = QListWidget()
        self.enzyme_list.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        self.enzyme_list.setMaximumHeight(80)
        for enzyme in sorted(ENZYMES):
            self.enzyme_list.addItem(enzyme)
        self.enzyme_list.itemSelectionChanged.connect(self._fill_sites)
        self.enzyme_row = group.add_row("Restriction enzymes / sites", self.enzyme_list)
        self.enzyme_label = group.label_for(self.enzyme_list)
        self.site_box = QComboBox()
        self.site_box.currentIndexChanged.connect(lambda _index: self.refresh())
        self.site_row = group.add_row("Recognition site to highlight", self.site_box)
        self.site_label = group.label_for(self.site_box)
        for widget in (self.enzyme_row, self.enzyme_label, self.site_row, self.site_label):
            widget.setVisible(self.rna)

        if self.rna:
            self.editor = QPlainTextEdit()
            self.editor.setFont(QFont(host.MONOSPACE_FONT, 12))
            self.editor.setMinimumHeight(220)
            self.editor.setToolTip(EDITOR_HELP)
            self.editor.textChanged.connect(self._on_editor_changed)
            group.add_row("Construct DNA (editable)", self.editor)
        else:
            self.track = SequenceTrackView()
            self.track.setToolTip(TRACK_HELP)
            self.track.sequenceEdited.connect(lambda _sequence: self._on_editor_changed())
            # The finished construct is read, not annotated: the only places
            # marked on it are the ones the frame depends on.
            self.track.set_features_shown(False)
            group.add_widget(self.track)
        self.editor_caption = QLabel("")
        self.editor_caption.setObjectName("muted")
        self.editor_caption.setWordWrap(True)
        group.add_widget(self.editor_caption)
        self.editor_notice = NoticeBar()
        group.add_widget(self.editor_notice)

        row = QWidget()
        self.edit_buttons = row
        buttons = QHBoxLayout(row)
        buttons.setContentsMargins(0, 0, 0, 0)
        self.update_button = QPushButton(
            "Update RNA validation" if self.rna else "Update Translation"
        )
        self.update_button.setObjectName("primary")
        self.update_button.clicked.connect(self.refresh_translation)
        self.undo_button = QPushButton("Undo last DNA edit")
        self.undo_button.clicked.connect(lambda: self._restore(False))
        self.reset_button = QPushButton("Reset DNA to loaded sequence")
        self.reset_button.clicked.connect(lambda: self._restore(True))
        for button in (self.update_button, self.undo_button, self.reset_button):
            buttons.addWidget(button)
        buttons.addStretch(1)
        group.add_widget(row)
        self.stale_notice = NoticeBar()
        group.add_widget(self.stale_notice)

        self.transcript_box = SequenceBox()
        self.transcript_caption = QLabel(RNA_TRANSCRIPT_NOTE)
        self.transcript_caption.setObjectName("muted")
        self.transcript_caption.setWordWrap(True)
        group.add_widget(self.transcript_box)
        group.add_widget(self.transcript_caption)
        for widget in (self.transcript_box, self.transcript_caption):
            widget.setVisible(self.rna)

        self.site_caption = QLabel("")
        self.site_caption.setObjectName("muted")
        self.site_caption.setWordWrap(True)
        group.add_widget(self.site_caption)

        self.checks_table = ResultTable(empty_text="No check has been run yet.")
        self.junctions_table = ResultTable(empty_text="No cloning junction was reported.")
        self.sites_table = ResultTable(empty_text="No cloning site was selected.")
        self.primers_table = ResultTable(empty_text="No primer was recorded.")
        self.validation_table = ResultTable(empty_text="No GOI is selected.")
        for title, table in (
            ("RNA construct checks", self.checks_table),
            ("Cloning junctions", self.junctions_table),
            ("Selected cloning-site state", self.sites_table),
            ("RNA context, primers and evidence", self.primers_table),
            ("GOI and junction validation", self.validation_table),
        ):
            caption = QLabel(title)
            caption.setStyleSheet(SECTION_HEADING_STYLE)
            group.add_widget(caption)
            group.add_widget(table)
            table.setProperty("caption_widget", caption)
        self.findings_notice = NoticeBar()
        group.add_widget(self.findings_notice)
        if not self.rna:
            # The finished construct is read without its annotations; they are
            # still carried into the exported file. Only what an edit unsettled
            # is reported, because that would travel into the file too.
            self.features_notice = NoticeBar()
            group.add_widget(self.features_notice)
            self._build_integrity(group)
        self.annotation_group = group

    def use_external_editor(self, note: str) -> None:
        """Put this panel's own DNA editor away; something else holds the bases.

        A host that gives the reader a better editor — the plasmid workbench,
        which draws the map and the bases together and moves the annotations
        with an edit — calls this so the construct is not editable in two
        places at once. Everything else the panel does is unchanged: it still
        reads the DNA it was last loaded with, checks it, reports its features
        and draws and exports its map. The host reloads it when the record it
        holds changes.
        """

        self._external_note = str(note or "")
        for widget in (self.track, self.editor, self.edit_buttons):
            if widget is not None:
                widget.hide()
        if self.construct is not None:
            self.refresh()
        else:
            self.editor_caption.setText(self._external_note)

    def _editor_text(self) -> str:
        """The DNA as the person has it now, from whichever view holds it."""

        if self.editor is not None:
            return self.editor.toPlainText()
        return self.track.sequence() if self.track is not None else ""

    def _focus_region(self, construct) -> tuple[int, int, int]:
        """The gene to open on, and the frame its first base sets."""

        goi = self.selected_goi() if self.construct is construct else None
        if goi is None:
            goi = next((f for f in construct.features if f.get("cloneone_goi")), None)
        if goi is None:
            start, end = 0, min(len(construct.sequence), 2 * MARGIN)
        else:
            start = max(0, int(goi.get("start") or 0))
            end = max(start, int(goi.get("end") or start))
        anchor = start if self.frame_anchor is None else self.frame_anchor
        return start, end, anchor % 3

    def _show_sequence(self, construct, *, reopen: bool) -> None:
        """Put this DNA in the view. ``reopen`` returns it to the gene."""

        if self.editor is not None:
            self.editor.blockSignals(True)
            self.editor.setPlainText(wrapped_sequence(construct.sequence))
            self.editor.blockSignals(False)
            return
        if self.track is None:
            return
        start, end, anchor = self._focus_region(construct)
        if reopen:
            self.track.blockSignals(True)
            self.track.show_construct(
                construct.sequence,
                construct.features,
                focus_start=start,
                focus_end=end,
                frame_anchor=anchor,
            )
            self.track.blockSignals(False)
            return
        if self.track.sequence() != construct.sequence.upper():
            self.track.replace_sequence(construct.sequence)
        self.track.update_annotations(
            construct.features,
            focus_start=start,
            focus_end=end,
            # A frame chosen here stays chosen: only the opening view takes
            # its frame from the construct.
            frame_anchor=None if self.track.frame() else anchor,
        )

    def _on_editor_changed(self) -> None:
        self.stale = True
        self.stale_notice.warn(STALE_RNA if self.rna else STALE_CDS)
        self.map_artifacts = None
        self._update_ready()

    def _follow_opening_frame(self) -> None:
        """Say which frame the view opened in, so changing it means something.

        The view opens in the frame the construct is translated in — the one
        the reading-frame check found. The chooser is set to that frame rather
        than to +1, and moving it from there moves the codon view.
        """

        if self.track is None:
            return
        wanted = f"+{self.track.frame_anchor() + 1}"
        self.frame_box.blockSignals(True)
        self.frame_box.setCurrentIndex(max(0, self.frame_box.findData(wanted)))
        self.frame_box.blockSignals(False)
        self.track.set_frame(wanted)

    def _frame_chosen(self) -> None:
        """The chosen frame changes what the codon view reads, nothing else."""

        if self.track is not None:
            self.track.set_frame(self.frame())
        self.refresh()

    def _invalidate(self) -> None:
        self.stale = True
        self.map_artifacts = None
        self.stale_notice.warn(STALE_RNA if self.rna else STALE_CDS)
        self._update_ready()

    def commit_edit(self) -> bool:
        """Apply the edited DNA, remapping the annotations. False if it cannot be read."""

        try:
            updated = apply_review_sequence(self.construct, self._editor_text())
        except ValueError as exc:
            self.editor_error = str(exc)
            self.editor_notice.fail(self.editor_error)
            return False
        self.editor_error = ""
        self.editor_notice.clear()
        if updated.sequence != self.construct.sequence:
            self.history = (self.history + [deepcopy(self.construct)])[-5:]
            self.construct = updated
            self._fill_candidates()
        return True

    def refresh_translation(self) -> None:
        """Re-read the edited DNA and recompute what this review shows."""

        if not self.commit_edit():
            return
        if not self.rna:
            self.six_frames = six_frame_translations(self.construct.sequence, self.genetic_code())
        self.translation_snapshot = self.construct.sequence
        self.stale = False
        self.stale_notice.clear()
        self.refresh()

    def _restore(self, original: bool) -> None:
        if not original and not self.history:
            return
        self.construct = deepcopy(self.original) if original else self.history.pop()
        if original:
            self.history = []
        self._show_sequence(self.construct, reopen=True)
        self.editor_error = ""
        self.editor_notice.clear()
        self._fill_candidates()
        self._invalidate()
        self.refresh()

    # -- what the settings say ---------------------------------------------

    def genetic_code(self) -> int:
        return int(self.code_box.currentData() or 1)

    def frame(self) -> str:
        return str(self.frame_box.currentData() or "+1")

    def selected_enzymes(self) -> list[str]:
        return [item.text() for item in self.enzyme_list.selectedItems()]

    def selected_goi(self) -> dict | None:
        review_id = self.goi_box.currentData()
        if review_id is None:
            return None
        return next((f for f in self.construct.features if f.get("review_id") == review_id), None)

    def hits(self) -> list[dict]:
        circular = (self.construct.metadata or {}).get("topology") == "circular"
        return [
            hit
            for enzyme in self.selected_enzymes()
            for hit in recognition_hits(self.construct.sequence, enzyme, circular)
        ]

    def _fill_sites(self) -> None:
        hits = self.hits()
        self.site_box.blockSignals(True)
        self.site_box.clear()
        self.site_box.addItem("Choose a site", None)
        for index, hit in enumerate(hits):
            strand = "−" if hit["strand"] == -1 else "+"
            self.site_box.addItem(
                f"{hit['enzyme']}: {hit['start'] + 1}–{hit['end']} ({strand})", index
            )
        self.site_box.blockSignals(False)
        self.refresh()

    def ready(self) -> bool:
        """True when the review is up to date with the DNA now in the editor."""

        return bool(self.construct) and not self.stale and not self.editor_error

    # -- showing the review -------------------------------------------------

    def refresh(self) -> None:
        if self.construct is None:
            return
        measured = f"{len(self.construct.sequence):,} bp"
        if self._external_note:
            self.editor_caption.setText(f"{measured}. {self._external_note}")
        else:
            self.editor_caption.setText(
                f"Current construct: {measured}. " + EDITOR_HELP if self.rna else measured
            )
        self._show_sequence(self.construct, reopen=False)
        self._show_site()
        if self.rna:
            self._show_rna_review()
        else:
            self._show_cds_review()
        self._show_features()
        self._update_ready()

    def _show_site(self) -> None:
        hits = self.hits()
        index = self.site_box.currentData()
        if index is None or int(index) >= len(hits):
            self.site_caption.setText("")
            self.site_caption.hide()
            return
        hit = hits[int(index)]
        lines = [
            f"{hit['enzyme']} recognition: {hit['sequence']} at {hit['start'] + 1}–{hit['end']}"
            + (" (wraps origin)" if hit["wraps_origin"] else "")
        ]
        for cut in hit["cuts"]:
            lines.append(
                f"Cut boundaries: top after base {cut['top']}; bottom after base {cut['bottom']}. "
                + (
                    "Available in this sequence."
                    if cut["supported"]
                    else "Outside the linear sequence: cleavage cannot be established."
                )
            )
        self.site_caption.setText("\n".join(lines))
        self.site_caption.show()

    def _build_integrity(self, group) -> None:
        """The frame-integrity check: run on the construct, changing nothing."""

        caption = QLabel("Reading-frame integrity")
        caption.setStyleSheet(SECTION_HEADING_STYLE)
        group.add_widget(caption)
        self.integrity_button = QPushButton("Check reading-frame integrity")
        self.integrity_button.setObjectName("primary")
        self.integrity_button.clicked.connect(self.run_integrity_check)
        group.add_widget(self.integrity_button)
        self.integrity_table = ResultTable(empty_text="The check has not been run yet.")
        self.integrity_table.hide()
        group.add_widget(self.integrity_table)
        self.integrity_notice = NoticeBar()
        group.add_widget(self.integrity_notice)
        self.integrity_advice = QLabel("")
        self.integrity_advice.setObjectName("muted")
        self.integrity_advice.setWordWrap(True)
        self.integrity_advice.hide()
        group.add_widget(self.integrity_advice)

    def run_integrity_check(self) -> None:
        """Read the construct as a ribosome would, and say what is translated.

        Nothing is added to the construct and nothing is taken from it: where
        the frame is wrong, the check says what to change when it is cloned
        again.
        """

        if self.construct is None:
            return
        self.integrity_button.setEnabled(False)
        self.integrity_button.setText("Checking the reading frame…")
        QApplication.processEvents()
        try:
            self.integrity = check_frame_integrity(
                self.construct.sequence,
                self.construct.features,
                gene_sequence=self.gene_sequence,
            )
        finally:
            self.integrity_button.setEnabled(True)
            self.integrity_button.setText("Check the reading frame again")
        self._show_integrity()

    def _show_integrity(self) -> None:
        check = self.integrity
        if check is None:
            return
        self.integrity_table.show_rows(integrity_rows(check))
        self.integrity_table.show()
        text = "\n".join(check.findings)
        self.integrity_notice.clear()
        if check.ok:
            self.integrity_notice.inform(text or "The gene is translated as it was cloned.")
        else:
            self.integrity_notice.warn(text or check.status)
        self.integrity_advice.setText("\n".join(check.advice))
        self.integrity_advice.setVisible(bool(check.advice))
        # The view moves to the frame translation actually begins in, and
        # marks where that is.
        if self.track is not None and check.start is not None and check.strand == 1:
            self.track.set_frame(f"+{check.start % 3 + 1}")
            self.frame_box.blockSignals(True)
            self.frame_box.setCurrentIndex(
                max(0, self.frame_box.findData(f"+{check.start % 3 + 1}"))
            )
            self.frame_box.blockSignals(False)
            self._mark_translation_start()

    def _mark_translation_start(self) -> None:
        """Mark what the reading frame turns on: the RBS and the first ATG.

        Nothing else is drawn over the construct. The two marks are what the
        ribosome meets first, so the frame the gene is read in can be seen
        rather than taken on trust.
        """

        if self.track is None:
            return
        marks = []
        sequence = self.construct.sequence.upper()
        goi = self.selected_goi() or next(
            (f for f in self.construct.features if f.get("cloneone_goi")), None
        )
        gene_start = int(goi.get("start") or 0) if goi else None
        rbs = ribosome_binding_site(sequence, self.construct.features, before=gene_start)
        if rbs is not None:
            start, end, label = rbs
            marks.append({"start": start, "end": end, "label": label, "colour": COLOURS["teal"]})
        atg = sequence.find("ATG", rbs[1] if rbs else 0)
        if atg >= 0:
            marks.append(
                {
                    "start": atg,
                    "end": atg + 3,
                    "label": f"first ATG · base {atg + 1:,}",
                    "colour": COLOURS["navy"],
                }
            )
        self.track.set_marks(marks)

    def _table_visible(self, table: ResultTable, shown: bool) -> None:
        table.setVisible(shown)
        caption = table.property("caption_widget")
        if caption is not None:
            caption.setVisible(shown)

    def _show_rna_review(self) -> None:
        for table in (self.validation_table,):
            self._table_visible(table, False)
        if self.stale:
            for table in (
                self.checks_table,
                self.junctions_table,
                self.sites_table,
                self.primers_table,
            ):
                self._table_visible(table, False)
            self.transcript_box.set_sequence("")
            return
        details = rna_review_details(self.construct, self.selected_goi())
        self.transcript_box.set_sequence(details["transcript"])
        self.checks_table.show_rows(details["checks"])
        self.junctions_table.show_rows(details["junctions"])
        self.sites_table.show_rows(details["sites"])
        self.primers_table.show_rows(details["primers"])
        self._table_visible(self.checks_table, True)
        self._table_visible(self.junctions_table, True)
        self._table_visible(self.sites_table, bool(details["sites"]))
        self._table_visible(self.primers_table, bool(details["primers"]))
        self.findings_notice.clear()
        if details["warnings"]:
            self.findings_notice.warn("\n".join(details["warnings"]))
        elif self.selected_goi() is None:
            self.findings_notice.inform(NO_RNA_FEATURE)

    def _show_cds_review(self) -> None:
        for table in (
            self.checks_table,
            self.junctions_table,
            self.sites_table,
            self.primers_table,
        ):
            self._table_visible(table, False)
        self.findings_notice.clear()
        goi = self.selected_goi()
        if self.stale:
            self._table_visible(self.validation_table, False)
            return
        self._mark_translation_start()
        if goi is None:
            self._table_visible(self.validation_table, False)
            self.findings_notice.inform(NO_GOI)
            return
        check = goi_validation(self.construct, goi, self.frame(), self.genetic_code())
        if "protein" not in check:
            self._table_visible(self.validation_table, False)
            self.findings_notice.warn(check.get("reason", "GOI coordinates are unresolved."))
            return
        self.validation_table.show_rows(goi_validation_rows(check))
        self._table_visible(self.validation_table, True)
        notes = [f"Source protein comparison: {check['translation_check']}"]
        if check.get("reason"):
            notes.insert(0, check["reason"])
        if check["joined"]:
            notes.append(
                "Joined CDS: translation follows annotated parts. The displayed GOI frame "
                "describes its first coding base."
            )
        self.findings_notice.inform("\n".join(notes))

    # -- the annotations ---------------------------------------------------

    def _build_feature_report(self, group) -> None:
        """The construct's other annotations, and anything an edit unsettled."""

        caption = QLabel("Annotations on the construct")
        caption.setStyleSheet(SECTION_HEADING_STYLE)
        group.add_widget(caption)
        self.features_table = ResultTable(empty_text="This construct carries no other annotation.")
        group.add_widget(self.features_table)
        self.unresolved_table = ResultTable(empty_text="")
        group.add_widget(self.unresolved_table)
        self.features_notice = NoticeBar()
        group.add_widget(self.features_notice)

    def _build_features_group(self, layout) -> None:
        group = FormGroup("Add Features")
        layout.addWidget(group)
        caption = QLabel(
            "Coordinates, strand, type and qualifiers follow the current construct. Only the "
            "selected GOI name is editable."
        )
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        group.add_widget(caption)
        self.goi_name_field = QLineEdit()
        self.goi_name_field.editingFinished.connect(self._rename_goi)
        group.add_row("Selected annotation name", self.goi_name_field)
        self._build_feature_report(group)

        self.new_label = QLineEdit()
        group.add_row("Feature / gene name", self.new_label)
        self.new_type = QComboBox()
        for kind in review_feature_types(rna=self.rna):
            self.new_type.addItem(kind, kind)
        group.add_row("Feature type", self.new_type)
        self.new_start = QSpinBox()
        self.new_start.setRange(1, 1)
        group.add_row("Start (1-based)", self.new_start)
        self.new_end = QSpinBox()
        self.new_end.setRange(1, 1)
        group.add_row("End (inclusive)", self.new_end)
        self.new_strand = QComboBox()
        self.new_strand.addItem("Forward (+)", 1)
        self.new_strand.addItem("Reverse (−)", -1)
        group.add_row("Direction", self.new_strand)
        self.add_feature_button = QPushButton("Add feature")
        self.add_feature_button.clicked.connect(self._add_feature)
        group.add_widget(self.add_feature_button)

    def _show_features(self) -> None:
        goi = self.selected_goi()
        if self.goi_name_field is not None:
            self.goi_name_field.setText(str(goi.get("label", "")) if goi else "")
            self.goi_name_field.setEnabled(goi is not None)
        unresolved = (self.construct.metadata or {}).get("review_unmapped_features", [])
        if self.features_table is not None:
            others = [
                feature
                for feature in self.construct.features
                if not goi or feature.get("review_id") != goi.get("review_id")
            ]
            self.features_table.show_rows(review_feature_rows(others))
            self.unresolved_table.show_rows(review_feature_rows(unresolved))
            self.unresolved_table.setVisible(bool(unresolved))
        messages = []
        if unresolved:
            messages.append(UNRESOLVED_WARNING)
        if any(
            feature.get("review_status") == "sequence_changed"
            or feature.get("review_qualifier_warning")
            for feature in self.construct.features
        ):
            messages.append(CHANGED_ANNOTATION_WARNING)
        messages.extend((self.construct.metadata or {}).get("cloning_metadata_warnings", []))
        self.features_notice.clear()
        if messages:
            self.features_notice.warn("\n".join(messages))
        if self.goi_name_field is None:  # no annotation editor to bound
            return
        length = len(self.construct.sequence)
        self.new_start.setRange(1, max(1, length))
        self.new_end.setRange(1, max(1, length))
        if self.new_end.value() == 1:
            self.new_end.setValue(max(1, length))

    def _rename_goi(self) -> None:
        goi = self.selected_goi()
        name = self.goi_name_field.text().strip()
        if goi is None or not name or name == goi.get("label"):
            return
        updated = deepcopy(self.construct)
        feature = next(f for f in updated.features if f.get("review_id") == goi.get("review_id"))
        feature["label"] = name
        feature.setdefault("qualifiers", {})["label"] = [name]
        if str(feature.get("type", "")).lower() in {"cds", "gene"}:
            feature["qualifiers"]["gene"] = [name]
        updated.metadata["goi_name"] = name
        self.construct = updated
        self._fill_candidates()
        index = self.goi_box.findData(goi.get("review_id"))
        if index >= 0:
            self.goi_box.setCurrentIndex(index)
        self.refresh()

    def _add_feature(self) -> None:
        import hashlib

        label = self.new_label.text().strip()
        start = self.new_start.value()
        end = self.new_end.value()
        if not label or start > end:
            self.features_notice.fail("Supply a feature name and valid start/end coordinates.")
            return
        strand = int(self.new_strand.currentData())
        token = f"{label}:{start}:{end}:{strand}:{review_identity(self.construct)}"
        updated = deepcopy(self.construct)
        updated.features = merge_features(
            updated.features,
            [
                {
                    "type": str(self.new_type.currentData()),
                    "label": label,
                    "start": start - 1,
                    "end": end,
                    "strand": strand,
                    "parts": [{"start": start - 1, "end": end, "strand": strand}],
                    "qualifiers": {},
                    "review_id": "manual_" + hashlib.sha256(token.encode()).hexdigest()[:16],
                }
            ],
        )
        self.construct = updated
        self.new_label.clear()
        self._fill_candidates()
        self.refresh()

    # -- the map and the exports -------------------------------------------

    def _build_map_group(self, layout) -> None:
        group = FormGroup("Final Construct Map & Illustration")
        layout.addWidget(group)
        # Named after the construct that was loaded, which ``load`` fills in.
        # Never after the program: a title nobody wrote is a title nobody
        # recognizes on the illustration it ends up on.
        self.name_field = QLineEdit("")
        self.name_field.setPlaceholderText("The construct's own name")
        self.name_field.textChanged.connect(lambda _text: self._name_changed())
        group.add_row("Construct name", self.name_field)
        self.topology_box = QComboBox()
        self.topology_box.addItem("Circular", "circular")
        self.topology_box.addItem("Linear", "linear")
        self.topology_box.currentIndexChanged.connect(lambda _index: self._topology_changed())
        group.add_row("Map topology", self.topology_box)
        # An RNA cassette is illustrated at 600 dpi and says so; a DNA
        # construct is offered the choice the web page offers.
        self.dpi_box = QComboBox()
        for dpi in (600, 300):
            self.dpi_box.addItem(f"{dpi} dpi", dpi)
        self.dpi_row = group.add_row("Illustration resolution", self.dpi_box)
        self.dpi_label = group.label_for(self.dpi_box)
        for widget in (self.dpi_row, self.dpi_label):
            widget.setVisible(not self.rna)

        self.ack_check = QCheckBox(ACK_RNA if self.rna else ACK_CDS)
        self.ack_check.toggled.connect(lambda _on: self._update_ready())
        group.add_widget(self.ack_check)
        self.ready_notice = NoticeBar()
        group.add_widget(self.ready_notice)
        # The illustration is drawn here, and only here: the cloning stages
        # hand the construct on rather than drawing it from a sequence whose
        # annotation has not been read yet.
        self.map_button = QPushButton("Generate final map")
        self.map_button.setObjectName("primary")
        self.map_button.clicked.connect(self._generate_map)
        group.add_widget(self.map_button)
        self.map_view = ImageView()
        # Double-clicking the map saves it, the same export its button does.
        self.map_view.saveRequested.connect(lambda: self._export("tiff"))
        self.map_view.hide()
        group.add_widget(self.map_view)
        self.map_caption = QLabel("")
        self.map_caption.setObjectName("muted")
        self.map_caption.setWordWrap(True)
        self.map_caption.hide()
        group.add_widget(self.map_caption)

        row = QWidget()
        buttons = QHBoxLayout(row)
        buttons.setContentsMargins(0, 0, 0, 0)
        self.export_buttons = {}
        exports = (
            ("Save updated sequence (.fasta) to library", "fasta"),
            ("Save GenBank (.gb) to library", "genbank"),
            ("Save illustration (.tiff) to library", "tiff"),
        )
        for label, kind in exports:
            button = QPushButton(label)
            button.clicked.connect(lambda _checked=False, which=kind: self._export(which))
            buttons.addWidget(button)
            self.export_buttons[kind] = button
        buttons.addStretch(1)
        group.add_widget(row)
        caption = QLabel(EXPORT_NOTE)
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        group.add_widget(caption)
        self.map_group = group

    def _topology_changed(self) -> None:
        if self.construct is None:
            return
        updated = deepcopy(self.construct)
        updated.metadata["topology"] = str(self.topology_box.currentData())
        self.construct = updated
        self.map_artifacts = None
        if self.map_view is not None:
            self.map_view.hide()
        if self.map_caption is not None:
            self.map_caption.hide()
        self.refresh()

    def _update_ready(self) -> None:
        ready = self.ready()
        acknowledged = ready and self.ack_check.isChecked()
        self.ack_check.setEnabled(ready)
        if self.map_button is not None:
            self.map_button.setEnabled(acknowledged)
        for kind, button in self.export_buttons.items():
            button.setEnabled(acknowledged and (kind != "tiff" or self.map_artifacts is not None))
        self.ready_notice.clear()
        if not ready:
            self.ready_notice.warn(NOT_READY_RNA if self.rna else NOT_READY_CDS)

    def _name_changed(self) -> None:
        """A map drawn under the old name is no longer this construct's map."""

        if self.map_artifacts is None:
            return
        self.map_artifacts = None
        self.map_view.hide()
        self.map_caption.hide()
        self._update_ready()

    def construct_name(self) -> str:
        """What the illustration and the exports are titled.

        The construct's own name, as it was loaded, unless the person has
        typed another. ``_default_name`` is the record's name, not a phrase
        this tool invented.
        """

        return self.name_field.text().strip() or self._default_name or "construct"

    def _generate_map(self) -> None:
        from cloneone.legacy.visualization import final_map_artifacts

        topology = str(self.topology_box.currentData())
        dpi = 600 if self.rna else int(self.dpi_box.currentData())
        sites = [
            {
                "enzyme": hit["enzyme"],
                "recognition_start_0b": hit["start"],
                "position_0b": cut["top"],
                "cut_boundary": cut["top"],
            }
            for hit in self.hits()
            for cut in hit["cuts"]
            if cut["supported"]
        ]
        try:
            self.map_artifacts = final_map_artifacts(
                len(self.construct.sequence),
                self.construct.features,
                self.construct_name(),
                topology=topology,
                restriction_sites=sites,
                dpi=dpi,
            )
        except (ValueError, OSError) as exc:
            self.ready_notice.fail(f"Could not render final map: {exc}")
            return
        self.map_view.show_png(self.map_artifacts["preview_png"])
        self.map_view.show()
        self.map_caption.setText(
            f"{self.construct_name()} · {len(self.construct.sequence):,} bp"
            f" · {topology} · {dpi} dpi"
        )
        self.map_caption.show()
        self._update_ready()

    def exports(self) -> dict:
        return final_sequence_exports(
            self.construct,
            self.construct_name(),
            str(self.topology_box.currentData()),
            translation_sequence=self.translation_snapshot,
            acknowledge_review=True,
            genetic_code=self.genetic_code(),
        )

    def _export(self, which: str) -> None:
        stem = safe_export_stem(self.construct_name(), fallback="final_construct")
        if which == "tiff":
            if self.map_artifacts is None:
                return
            topology = str(self.topology_box.currentData())
            self.saveRequested.emit(
                ToolOutput(
                    data=self.map_artifacts["tiff"],
                    file_name=f"{stem}_{topology}.tiff",
                    mime="image/tiff",
                )
            )
            return
        outputs = self.exports()
        self.saveRequested.emit(
            ToolOutput(
                data=outputs[which].encode("utf-8"),
                file_name=f"{stem}.{'fasta' if which == 'fasta' else 'gb'}",
                mime="text/plain",
            )
        )
