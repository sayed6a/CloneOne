"""The tools that work on the construct the workbench is holding.

They sit down the left of the workbench and read the one record the three
views read. Nothing here edits the sequence: a tool asks a question of the
construct — where the enzymes cut it, what a stretch of it says — and answers
by pointing at bases. Picking an answer selects those bases in the editor and
shades them on the map, which is where the editing is done.

The genetic code is the workbench's, not this panel's: a translation here and
the frames under the bases are read with the one code, because two pickers for
the same choice is two chances for them to disagree.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.tools.widgets import CheckCombo, ResultTable, SequenceBox
from cloneone.services.restriction_mapping import POPULAR_ENZYMES, scan_restriction_sites
from cloneone.services.sequence_model import reverse_complement, translate

#: How a selection may be read: on the strand it is written on, or the other.
STRANDS = (("Plus strand", 1), ("Minus strand", -1))
#: Where in the selection the reading starts. A selection is a stretch of
#: DNA, not a gene: it need not begin on a codon boundary.
OFFSETS = (("From base 1", 0), ("From base 2", 1), ("From base 3", 2))
NO_SELECTION = "Select bases in the editor, or click a feature on the map."


def _muted(text: str) -> QLabel:
    label = QLabel(text)
    label.setObjectName("muted")
    label.setWordWrap(True)
    return label


def _heading(text: str) -> QLabel:
    label = QLabel(text)
    label.setStyleSheet("font-size: 12px; font-weight: 700;")
    return label


class WorkbenchTools(QWidget):
    """Restriction sites and translation, beside the construct they describe."""

    #: A stretch of the construct the reader picked out, 0-based, end-exclusive.
    regionChosen = Signal(int, int)
    #: Every site the last scan found, for the views to shade.
    sitesFound = Signal(list)
    #: Something the reader should be told.
    message = Signal(str)

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.model = None
        self._code = 1
        self._selection: tuple[int, int] | None = None
        self._sites: list[dict] = []
        self._enzymes: list[dict] = []
        # The rows as the table shows them, in the order they were handed
        # over, so a row chosen in the table can be traced back to its site
        # however the columns have been sorted since.
        self._shown: list[dict] = []
        self._found: list[dict] = []

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 8)
        layout.setSpacing(10)
        layout.addWidget(self._build_enzymes())
        layout.addWidget(self._build_translation())
        layout.addStretch(1)

    # -- the enzymes -------------------------------------------------------

    def _build_enzymes(self) -> QWidget:
        box = QWidget()
        column = QVBoxLayout(box)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(6)
        column.addWidget(_heading("Restriction enzymes"))

        self.enzyme_box = CheckCombo("No enzymes")
        self.enzyme_box.add_choices(POPULAR_ENZYMES, POPULAR_ENZYMES)
        self.enzyme_box.setToolTip("Which enzymes the construct is scanned for")
        column.addWidget(self.enzyme_box)

        self.unique_only = QCheckBox("Unique cutters only")
        self.unique_only.setToolTip(
            "Show only the enzymes that cut this construct exactly once, "
            "which are the ones a cloning step can be built on"
        )
        column.addWidget(self.unique_only)

        self.scan_button = QPushButton("Find the sites")
        column.addWidget(self.scan_button)

        self.enzyme_summary = _muted("Not scanned yet.")
        column.addWidget(self.enzyme_summary)

        self.site_table = ResultTable(empty_text="No sites found.")
        # Six rows and the rest scrolled: a long list of sites must not push
        # the translator off the bottom of the panel.
        self.site_table.fit_to_rows(6)
        # Three short columns sharing the width they are given. Sized to
        # their contents instead, the table asks for more room than this
        # column has and drags everything below it off the right-hand edge.
        header = self.site_table.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        # Stretching the last section as well as all of them gives that one
        # the leftovers twice over, and the heading runs off the panel.
        header.setStretchLastSection(False)
        column.addWidget(self.site_table)

        self.scan_button.clicked.connect(self.scan)
        self.unique_only.toggled.connect(self._fill_sites)
        self.site_table.rowSelected.connect(self._choose_site)
        return box

    def scan(self) -> None:
        """Ask the record where the chosen enzymes cut it."""

        self._sites = []
        self._enzymes = []
        if self.model is None:
            return
        chosen = self.enzyme_box.selected()
        if not chosen:
            self.enzyme_summary.setText("Choose at least one enzyme.")
            self.message.emit("Choose at least one enzyme to scan for.")
            self._fill_sites()
            return
        try:
            envelope = scan_restriction_sites(
                self.model.document(), chosen, topology=self.model.topology
            )
        except (ValueError, TypeError) as problem:
            self.enzyme_summary.setText(str(problem))
            self.message.emit(str(problem))
            self._fill_sites()
            return
        results = envelope.results
        self._enzymes = list(results.get("enzyme_rows") or [])
        self._sites = list(results.get("site_rows") or [])
        counts = results.get("counts") or {}
        self.enzyme_summary.setText(
            f"{counts.get('sites', 0):,} sites · {counts.get('unique', 0)} cut once · "
            f"{counts.get('non_cutters', 0)} do not cut"
        )
        self._fill_sites()

    def sites(self) -> list[dict]:
        """The sites the last scan found, after the filter that is set."""

        once = {row["enzyme"] for row in self._enzymes if int(row.get("count", 0)) == 1}
        if self.unique_only.isChecked():
            return [row for row in self._sites if row["enzyme"] in once]
        return list(self._sites)

    def _fill_sites(self) -> None:
        self._found = self.sites()
        self._shown = [
            {
                "Enzyme": row["enzyme"],
                "Site": f"{int(row['recognition_start_1b']):,}",
                "Cut at": (
                    f"{int(row['cut_boundary_0b']):,}"
                    if row.get("cleavage_supported")
                    else "not supported"
                ),
            }
            for row in self._found
        ]
        self.site_table.show_rows(self._shown)
        self.sitesFound.emit(
            [
                (int(row["recognition_start_0b"]), int(row["recognition_end_0b"]))
                for row in self._found
            ]
        )

    def _choose_site(self, row: dict) -> None:
        """A row picked in the table points at the bases it was found in.

        The table hands back a copy of the row and may have been sorted since
        it was filled, so the row is matched by what it says rather than by
        where it sits. An enzyme and a position name one site between them.
        """

        for position, shown in enumerate(self._shown):
            if shown == row and position < len(self._found):
                site = self._found[position]
                self.regionChosen.emit(
                    int(site["recognition_start_0b"]), int(site["recognition_end_0b"])
                )
                return

    # -- the translation ---------------------------------------------------

    def _build_translation(self) -> QWidget:
        box = QWidget()
        column = QVBoxLayout(box)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(6)
        column.addWidget(_heading("Translate the selection"))

        self.selection_label = _muted(NO_SELECTION)
        column.addWidget(self.selection_label)

        choices = QHBoxLayout()
        choices.setContentsMargins(0, 0, 0, 0)
        choices.setSpacing(6)
        self.strand_box = QComboBox()
        for label, value in STRANDS:
            self.strand_box.addItem(label, value)
        self.strand_box.setToolTip("Which strand the selected bases are read on")
        choices.addWidget(self.strand_box, 1)
        self.offset_box = QComboBox()
        for label, value in OFFSETS:
            self.offset_box.addItem(label, value)
        self.offset_box.setToolTip("Where in the selection the first codon starts")
        choices.addWidget(self.offset_box, 1)
        column.addLayout(choices)

        self.translate_button = QPushButton("Translate")
        self.translate_button.setEnabled(False)
        column.addWidget(self.translate_button)

        self.protein_summary = _muted("")
        column.addWidget(self.protein_summary)
        self.protein_box = SequenceBox()
        self.protein_box.hide()
        column.addWidget(self.protein_box)

        self.translate_button.clicked.connect(self.translate_selection)
        self.strand_box.currentIndexChanged.connect(self._retranslate)
        self.offset_box.currentIndexChanged.connect(self._retranslate)
        return box

    def protein(self) -> str:
        return self.protein_box.text()

    def translate_selection(self) -> None:
        """Read the selected bases as protein, on the strand and frame chosen."""

        if self.model is None or self._selection is None:
            self.message.emit("Select the bases to translate first.")
            return
        start, end = self._selection
        bases = self.model.region(start, end)
        if int(self.strand_box.currentData() or 1) == -1:
            bases = reverse_complement(bases)
        bases = bases[int(self.offset_box.currentData() or 0) :]
        residues = translate(bases, self._code)
        self.protein_box.set_sequence(residues)
        self.protein_box.setVisible(bool(residues))
        remainder = len(bases) % 3
        trailing = (
            f" · {remainder} base{'s' if remainder != 1 else ''} left over" if remainder else ""
        )
        stops = residues.count("*")
        self.protein_summary.setText(
            f"{len(residues):,} residues · {stops} stop{'s' if stops != 1 else ''}{trailing}"
        )

    def _retranslate(self) -> None:
        """Changing the strand or the frame re-reads what is already shown."""

        if self.protein_box.text():
            self.translate_selection()

    # -- what the workbench tells it ---------------------------------------

    def set_model(self, model) -> None:
        self.model = model
        self.set_selection(None)
        self._sites = []
        self._enzymes = []
        self.enzyme_summary.setText("Not scanned yet.")
        self._fill_sites()

    def set_genetic_code(self, code: int) -> None:
        self._code = int(code)
        self._retranslate()

    def set_selection(self, selection: tuple[int, int] | None) -> None:
        """What the editor has selected, which is what Translate reads."""

        self._selection = selection
        self.translate_button.setEnabled(selection is not None)
        if selection is None:
            self.selection_label.setText(NO_SELECTION)
            self.protein_box.set_sequence("")
            self.protein_box.hide()
            self.protein_summary.setText("")
            return
        start, end = selection
        self.selection_label.setText(f"{start + 1:,}–{end:,} · {end - start:,} bp selected")
        self._retranslate()
