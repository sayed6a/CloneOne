"""Final Construct Annotation: a finished construct, read and corrected.

The construct opens in the plasmid workbench — the ring, the line and the
bases, all reading one record — and below it the panel the cloning tools end
on carries the reading-frame check, the feature report and the final map.
The workbench is the only place the bases are edited; the panel reads what
the workbench holds and is reloaded whenever the record changes, so there is
one construct here and not two.

Nothing is designed here and no base is changed that the person does not
change. A corrected construct is saved beside the original, under its own
name, so what the cloning run produced is never written over.
"""

from __future__ import annotations

from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QHBoxLayout, QLabel, QRadioButton, QWidget

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.tools.construct_review import ConstructReviewPanel
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.workbench import PlasmidWorkbench
from cloneone.legacy.final_review_tools import construct_from_record
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.plasmid_mapping import genbank_export

METHOD = (
    "<b>What this tool does, and what it does not</b><br>"
    "&bull; The construct is read as it was saved: its bases are not re-designed, and no "
    "edit is made that you do not make here.<br>"
    "&bull; Feature coordinates are remapped after an edit; a feature whose position can no "
    "longer be resolved is listed as unmapped rather than moved by guesswork.<br>"
    "&bull; The reading-frame check reports what the ribosome would read. It never inserts or "
    "removes a base to make a frame work.<br>"
    "&bull; Internal coordinates are 0-based half-open; what is shown is 1-based inclusive."
)

ANNOTATED_SUFFIX = "annotated"
#: How long the review waits after an edit before reading the construct
#: again. Typing a run of bases is one edit per keystroke, and reading a
#: construct back takes a fifth of a second: without this the bases would
#: arrive a word behind the fingers.
REREAD_DELAY_MS = 350
WORKBENCH_NOTE = (
    "The bases are edited in the workbench above. This review reads the construct the "
    "workbench holds, and is read again whenever it changes."
)


class ConstructAnnotationScreen(ToolScreen):
    route = "final-construct-annotation"
    title = "Final Construct Annotation"
    description = (
        "Read a finished construct from the library, correct its annotation, check its "
        "reading frame and draw its map. The corrected construct is saved beside the original."
    )
    run_label = "Read this construct"
    method_text = METHOD
    input_title = "1  Final construct"

    def __init__(self, store, item_id=None, parent=None):
        self.review_panel: ConstructReviewPanel | None = None
        self.workbench: PlasmidWorkbench | None = None
        self._frame_anchor: int | None = None
        self._gene_sequence = ""
        super().__init__(store, item_id=item_id, parent=parent)
        self._reread_timer = QTimer(self)
        self._reread_timer.setSingleShot(True)
        self._reread_timer.setInterval(REREAD_DELAY_MS)
        self._reread_timer.timeout.connect(self._reread_edited)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  The construct as it was saved")
        group.set_help(
            "The topology is read from the record. Change it here only where the record is "
            "wrong about it: a circular plasmid read as linear has no junction across its end."
        )
        self.linear = QRadioButton("linear")
        self.circular = QRadioButton("circular")
        self.linear.setChecked(True)
        row = QWidget()
        line = QHBoxLayout(row)
        line.setContentsMargins(0, 0, 0, 0)
        line.addWidget(self.linear)
        line.addWidget(self.circular)
        line.addStretch(1)
        group.add_stacked("Topology", row)
        self.summary_note = QLabel("")
        self.summary_note.setObjectName("muted")
        self.summary_note.setWordWrap(True)
        group.add_widget(self.summary_note)
        self.annotation_group = group

    # -- the item ----------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is MoleculeType.PROTEIN:
            self.notice.fail(
                "A construct is DNA or RNA. Choose the cloned sequence, not its protein."
            )
            self.run_bar.set_ready(False, "")
            return
        (self.circular if document.topology == "circular" else self.linear).setChecked(True)
        count = len(document.features or [])
        self.summary_note.setText(
            f"{len(document.sequence):,} bp · {document.topology} · "
            + (f"{count} annotated feature{'s' if count != 1 else ''}" if count else "no feature")
            + (
                ""
                if count
                else ". Nothing is annotated yet; the gene and its parts can be named below."
            )
        )
        super().on_item_loaded(document)

    def construct_name(self) -> str:
        """What this construct is called: the name it was saved under.

        The library record's name, not the one inside the file. A record
        written by another program — or by an older CloneOne, which put its
        own name in the GenBank LOCUS line — carries a name that has nothing
        to do with the construct, and that name should never reach a title.
        """

        if self.item_name:
            return self.item_name
        return str(getattr(self.document, "name", "") or "construct")

    def read_settings(self) -> dict:
        return {"circular": self.circular.isChecked()}

    def running_text(self) -> str:
        return "Reading the construct…"

    # -- running -----------------------------------------------------------

    @staticmethod
    def _record_of(document, circular: bool) -> dict:
        """The record ``final_review_tools`` reads a construct from."""

        return {
            "sequence": document.sequence,
            "features": [dict(feature) for feature in (document.features or [])],
            "topology": "circular" if circular else "linear",
            "name": document.name,
            "record_id": document.record_id,
            "record_name": document.name,
            "description": document.description,
            "annotations": dict(document.annotations or {}),
            "dbxrefs": list(getattr(document, "dbxrefs", None) or []),
            "source_filename": getattr(document.source, "file_name", "") or "",
            "format": "sequence",
        }

    def run(self, document, settings):
        construct = construct_from_record(self._record_of(document, settings["circular"]))
        if not construct.success:
            raise ValueError(construct.message or "CloneOne could not read that construct.")
        # The name the exports are written under: the original, kept.
        construct.metadata["goi_name"] = f"{self.construct_name()} {ANNOTATED_SUFFIX}"
        # The gene's own first base, so the codon view reads its codons as
        # codons rather than in the frame the record happens to start in.
        gene = self._annotated_gene(construct)
        return {"construct": construct, "gene": gene}

    @staticmethod
    def _annotated_gene(construct) -> tuple[int | None, str]:
        """Where the coding sequence starts, and the gene itself."""

        coding = [
            feature
            for feature in (construct.features or [])
            if str(feature.get("type", "")).lower() == "cds"
        ]
        if len(coding) != 1:
            return None, ""
        try:
            start = int(coding[0].get("start"))
            end = int(coding[0].get("end"))
        except (TypeError, ValueError):
            return None, ""
        if not 0 <= start < end <= len(construct.sequence):
            return None, ""
        return start, construct.sequence[start:end]

    def show_results(self, result) -> None:
        construct = result["construct"]
        self._frame_anchor, self._gene_sequence = result["gene"]

        # The construct itself, drawn and editable: the ring, the line and
        # the bases, all one record. This is where an edit is made.
        self.workbench = PlasmidWorkbench(
            self._workbench_document(construct), name=self.construct_name()
        )
        self.workbench.saveRequested.connect(self._keep_edited)
        self.workbench.documentChanged.connect(self._reread_timer.start)
        self.add_result_section("The construct", self.workbench, shown=True)

        panel = ConstructReviewPanel(rna=False)
        panel.saveRequested.connect(
            lambda output: self.resultProduced.emit(output, self.input_ids())
        )
        self.review_panel = panel
        self.add_result_section("Annotation and review", panel, shown=True)
        panel.load(
            construct,
            circular=self._is_circular(construct),
            frame_anchor=self._frame_anchor,
            gene_sequence=self._gene_sequence,
            name=self.construct_name(),
        )
        # Put the panel's own DNA editor away only once it holds a construct,
        # so the note it shows is written over the measurement, not under it.
        panel.use_external_editor(WORKBENCH_NOTE)

    @staticmethod
    def _is_circular(construct) -> bool:
        return (construct.metadata or {}).get("topology") == "circular"

    def _workbench_document(self, construct) -> SequenceDocument:
        """The construct as a record the workbench can hold and give back."""

        source = self.document
        return SequenceDocument(
            name=str((construct.metadata or {}).get("goi_name") or source.name),
            sequence=construct.sequence,
            molecule_type=source.molecule_type,
            topology="circular" if self._is_circular(construct) else "linear",
            source=source.source,
            record_id=source.record_id,
            description=source.description,
            features=[dict(feature) for feature in (construct.features or [])],
            annotations=dict(source.annotations or {}),
        )

    def reread_now(self) -> None:
        """Read the edited construct at once rather than after the wait."""

        self._reread_timer.stop()
        self._reread_edited()

    def _reread_edited(self) -> None:
        """The workbench changed the construct, so the review reads it again.

        Every check below is a statement about a sequence. Left alone after an
        edit it would be a statement about a sequence that no longer exists,
        which is worse than no statement at all.
        """

        if self.workbench is None or self.review_panel is None:
            return
        document = self.workbench.document()
        construct = construct_from_record(
            self._record_of(document, document.topology == "circular")
        )
        if not construct.success:
            self.notice.fail(construct.message or "CloneOne could not read the edited construct.")
            return
        construct.metadata["goi_name"] = f"{self.construct_name()} {ANNOTATED_SUFFIX}"
        self.review_panel.load(
            construct,
            circular=document.topology == "circular",
            frame_anchor=self._frame_anchor,
            gene_sequence=self._gene_sequence,
            name=self.construct_name(),
        )
        self.review_panel.use_external_editor(WORKBENCH_NOTE)

    def _keep_edited(self, document) -> None:
        """The edited construct on its way to the Save sheet, as a new record."""

        stem = safe_export_stem(
            f"{self.construct_name()} {ANNOTATED_SUFFIX}", fallback="construct"
        )
        try:
            text = genbank_export(document, document.features, topology=document.topology)
            suffix = "gb"
        except (TypeError, ValueError):
            text = f">{document.name}\n{document.sequence}\n"
            suffix = "fasta"
        self.resultProduced.emit(
            ToolOutput(
                data=text.encode("utf-8"),
                file_name=f"{stem}.{suffix}",
                mime="text/plain",
            ),
            self.input_ids(),
        )
