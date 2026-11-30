"""Final Construct Annotation: a finished construct, read and corrected.

The same panel the cloning tools end on — the annotation editor, the
reading-frame check, the codon view and the final map — reached from the
library instead of from a cloning run. Nothing is designed here and no base
is changed that the person does not change: ``final_review_tools`` applies
an edit and remaps the annotations, and the checks only report.

A corrected construct is saved beside the original, under its own name, so
what the cloning run produced is never written over.
"""

from __future__ import annotations

from PySide6.QtWidgets import QHBoxLayout, QLabel, QRadioButton, QWidget

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.construct_review import ConstructReviewPanel
from cloneone.desktop.tools.screen import ToolScreen
from final_review_tools import construct_from_record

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
        super().__init__(store, item_id=item_id, parent=parent)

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

    def read_settings(self) -> dict:
        return {"circular": self.circular.isChecked()}

    def running_text(self) -> str:
        return "Reading the construct…"

    # -- running -----------------------------------------------------------

    def run(self, document, settings):
        record = {
            "sequence": document.sequence,
            "features": [dict(feature) for feature in (document.features or [])],
            "topology": "circular" if settings["circular"] else "linear",
            "name": document.name,
            "record_id": document.record_id,
            "record_name": document.name,
            "description": document.description,
            "annotations": dict(document.annotations or {}),
            "dbxrefs": list(document.dbxrefs or []),
            "source_filename": getattr(document.source, "file_name", "") or "",
            "format": "sequence",
        }
        construct = construct_from_record(record)
        if not construct.success:
            raise ValueError(construct.message or "CloneOne could not read that construct.")
        # The name the exports are written under: the original, kept.
        construct.metadata["goi_name"] = f"{document.name} {ANNOTATED_SUFFIX}"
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
        anchor, gene = result["gene"]
        panel = ConstructReviewPanel(rna=False)
        panel.saveRequested.connect(
            lambda output: self.resultProduced.emit(output, self.input_ids())
        )
        self.review_panel = panel
        self.add_result_section("Annotation and review", panel, shown=True)
        panel.load(
            construct,
            circular=(construct.metadata or {}).get("topology") == "circular",
            frame_anchor=anchor,
            gene_sequence=gene,
        )
