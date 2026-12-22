"""Sequence Alignment: two sequences, or several, aligned here.

The alignment itself is ``cloneone.services.alignment``: Needleman–Wunsch
with Gotoh's affine gaps for a pair, and a progressive alignment over a
neighbour-joining guide tree for more than two. Nothing is installed and
nothing is sent anywhere.
"""

from __future__ import annotations

from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QPlainTextEdit,
    QPushButton,
    QWidget,
)

from cloneone.core.contracts import MoleculeType
from cloneone.desktop import host
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, ResultTable
from cloneone.services import alignment as science_alignment
from cloneone.services.alignment import (
    DNA,
    MAX_LENGTH,
    MAX_SEQUENCES,
    PROTEIN,
    align_sequences,
    alignment_clustal,
    alignment_fasta,
    difference_rows,
    identity_rows,
    pairwise,
)
from cloneone.services.export_branding import safe_export_stem

METHOD = (
    "<b>How the alignment is made, and what that means</b><br>"
    "&bull; Two sequences are aligned end to end by Needleman and Wunsch's method with "
    "Gotoh's affine gaps. A gap at either end costs nothing: a shorter read is not a "
    "deletion.<br>"
    "&bull; More than two are aligned progressively: every pair is scored, a guide tree is "
    "built by neighbour-joining, and the tree is walked from the closest pair outwards. Each "
    "sequence is then taken out and realigned to the rest, and the change is kept only where "
    "the sum-of-pairs score improves.<br>"
    "&bull; A progressive alignment is a heuristic. A column placed early is revisited only "
    "by that refinement pass, so an alignment of distant sequences is a hypothesis to look "
    "at, not an answer to quote.<br>"
    "&bull; Identity is counted over the columns where both sequences have a residue. Gaps "
    "are counted and reported separately, so an insertion does not read as a difference in "
    "sequence.<br>"
    "&bull; DNA is scored +5 / −4 with gaps −10 and −0.5; protein with BLOSUM62 and gaps "
    "−11 and −1."
)


class SequenceAlignmentScreen(ToolScreen):
    route = "sequence-alignment"
    title = "Sequence Alignment"
    description = (
        "Align the chosen sequence with one or more others from the library: the alignment "
        "itself, what differs, and how alike each pair is."
    )
    run_label = "Align"
    method_text = METHOD
    method_sources = (science_alignment,)

    def __init__(self, store, item_id=None, parent=None):
        self.others: list = []
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Sequences to align with it")
        group.set_help(
            f"The chosen sequence is the reference. Add up to {MAX_SEQUENCES - 1} more, each "
            f"of {MAX_LENGTH:,} residues or fewer. Two sequences are aligned as a pair; more "
            "are aligned progressively."
        )
        self.other_list = QListWidget()
        self.other_list.setMaximumHeight(96)
        group.add_stacked("Added sequences", self.other_list)
        buttons = QWidget()
        row = QHBoxLayout(buttons)
        row.setContentsMargins(0, 0, 0, 0)
        self.add_button = QPushButton("Add a sequence from library…")
        self.add_button.clicked.connect(self._choose_other)
        self.clear_button = QPushButton("Clear")
        self.clear_button.clicked.connect(self._clear_others)
        row.addWidget(self.add_button)
        row.addWidget(self.clear_button)
        row.addStretch(1)
        group.add_widget(buttons)

        settings = self.add_settings_group("3  Scoring")
        self.molecule_box = QComboBox()
        self.molecule_box.addItem("DNA / RNA (+5 / −4)", DNA)
        self.molecule_box.addItem("Protein (BLOSUM62)", PROTEIN)
        settings.add_stacked("Residues and matrix", self.molecule_box)
        self.refine_check = QCheckBox("Refine the alignment by realigning each sequence once")
        self.refine_check.setChecked(True)
        settings.add_widget(self.refine_check)
        self.refine_note = QLabel(
            "Refinement doubles the work and only keeps a change that scores better."
        )
        self.refine_note.setObjectName("muted")
        self.refine_note.setWordWrap(True)
        settings.add_widget(self.refine_note)

    # -- the item ----------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        protein = document.molecule_type is MoleculeType.PROTEIN
        self.molecule_box.setCurrentIndex(1 if protein else 0)
        super().on_item_loaded(document)
        self._update_ready()

    def _choose_other(self) -> None:
        from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            extensions=SEQUENCE_EXTENSIONS,
            title="Choose a sequence to align",
            parent=self,
        )
        self._picker = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            from cloneone.desktop.item_reader import read_item

            record = self.store.index.get(dialog.chosen_id)
            content = read_item(self.store.item_path(record.rel_path))
            if content.error or not content.documents:
                self.notice.fail(content.error or "That item holds no sequence record.")
                return
            document = content.documents[0]
            self.others.append((record.name, document))
            self.other_list.addItem(f"{record.name} · {document.length:,} residues")
            self._update_ready()

        dialog.finished.connect(chosen)
        dialog.open()

    def _clear_others(self) -> None:
        self.others = []
        self.other_list.clear()
        self._update_ready()

    def _update_ready(self) -> None:
        if self.document is None:
            return
        if not self.others:
            self.run_bar.set_ready(False, "Add a sequence to align this one with.")
            return
        self.run_bar.set_ready(True, "")

    def read_settings(self) -> dict:
        # The name the person gave the item in the library, not the name
        # inside the file: the alignment is read by the person's own names.
        record = self.store.index.get(self.item_id) if self.item_id else None
        return {
            "molecule": str(self.molecule_box.currentData()),
            "refine": self.refine_check.isChecked(),
            "reference": record.name if record is not None else "",
            "others": [(name, document.sequence) for name, document in self.others],
        }

    def running_text(self) -> str:
        return "Aligning…"

    # -- running -----------------------------------------------------------

    def run(self, document, settings):
        molecule = settings["molecule"]
        reference = settings.get("reference") or document.name
        records = [(reference, document.sequence), *settings["others"]]
        alignment = align_sequences(records, molecule=molecule, refine=settings["refine"])
        pair = None
        if len(records) == 2:
            pair = pairwise(
                records[0][0], records[0][1], records[1][0], records[1][1], molecule=molecule
            )
        return {"alignment": alignment, "pair": pair, "name": reference}

    def show_results(self, result) -> None:
        alignment = result["alignment"]
        pair = result["pair"]
        metrics = MetricRow()
        values = [
            ("Sequences", f"{len(alignment.names)}"),
            ("Columns", f"{alignment.columns:,}"),
            ("Identical columns", f"{alignment.conserved:,}"),
        ]
        if pair is not None:
            values += [
                ("Identity", f"{pair.identity:.2f}%"),
                ("Differences", f"{pair.mismatches:,}"),
                ("Gapped columns", f"{pair.gaps:,}"),
            ]
        elif alignment.refined:
            values.append(("Improved by refinement", f"{alignment.refined}"))
        metrics.show_metrics(values)
        self.add_result_widget(metrics)

        view = QPlainTextEdit()
        view.setReadOnly(True)
        font = QFont(host.MONOSPACE_FONT)
        font.setStyleHint(QFont.StyleHint.Monospace)
        font.setPointSize(11)
        view.setFont(font)
        view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        view.setMinimumHeight(260)
        view.setPlainText(alignment_clustal(alignment))
        self.add_result_section("The alignment", view, shown=True)

        if pair is not None:
            differences = ResultTable(empty_text="The two sequences are identical.")
            differences.fit_to_rows(12)
            differences.show_rows(difference_rows(pair))
            self.add_result_section("What differs", differences, shown=True)
        else:
            identity = ResultTable()
            identity.fit_to_rows(MAX_SEQUENCES)
            identity.show_rows(identity_rows(alignment))
            self.add_result_section("Identity between each pair (%)", identity, shown=True)
            order = QLabel("Guide-tree order: " + " · ".join(alignment.guide_order))
            order.setObjectName("muted")
            order.setWordWrap(True)
            self.add_result_widget(order)

        stem = safe_export_stem(result["name"], fallback="alignment")
        self.add_save_button(
            "Save the alignment as FASTA to library",
            lambda: ToolOutput(
                data=alignment_fasta(alignment).encode("utf-8"),
                file_name=f"{stem}_aligned.fasta",
                mime="text/plain",
            ),
        )
        self.add_save_button(
            "Save the alignment as CLUSTAL to library",
            lambda: ToolOutput(
                data=alignment_clustal(alignment).encode("utf-8"),
                file_name=f"{stem}_aligned.aln",
                mime="text/plain",
            ),
        )
