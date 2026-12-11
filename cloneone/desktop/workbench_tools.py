"""The tools that work on the construct the workbench is holding.

They sit down the left of the workbench and read the one record the three
views read. Nothing here edits the sequence: the panel asks a question of the
construct — where the chosen enzymes cut it — and answers by pointing at
bases. Every site found is marked in blue wherever the construct is drawn, on
the ring, on the line and under the bases, so the answer is read off the map
rather than off a table of numbers; picking a row selects that one site.

Reading a stretch as protein is not here. The bases carry their reading frames
under them, and the Translate tool does the full six-frame job, so a third
translator in this panel was one more place for the same answer to differ.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QHeaderView,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.tools.widgets import CheckCombo, ResultTable
from cloneone.services.restriction_mapping import POPULAR_ENZYMES, scan_restriction_sites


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
    """Restriction sites, beside the construct they were found in."""

    #: A stretch of the construct the reader picked out, 0-based, end-exclusive.
    regionChosen = Signal(int, int)
    #: Every site the last scan found, for the views to mark. Each is a dict
    #: of ``enzyme``, ``start`` and ``end`` (0-based, end-exclusive), so a
    #: view can write the enzyme's name beside the bases it cuts.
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

        # Every enzyme is ticked to begin with, which is a long list to clear
        # one at a time when only two or three are wanted. This empties it and
        # fills it again in one click.
        self.all_enzymes = QCheckBox("All enzymes")
        self.all_enzymes.setTristate(True)
        self.all_enzymes.setToolTip("Tick every enzyme in the list, or clear them all")
        column.addWidget(self.all_enzymes)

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
        self.all_enzymes.clicked.connect(self._take_all_enzymes)
        self.enzyme_box.selectionChanged.connect(self._follow_enzymes)
        self._follow_enzymes()
        return box

    def _take_all_enzymes(self) -> None:
        """The tick was clicked: take every enzyme, or none of them.

        Qt walks a three-state box round to part-ticked on its own, which is
        not a state a person can ask for here — the list is either all of it
        or none of it — so the click decides from what is ticked now.
        """

        wanted = len(self.enzyme_box.selected()) < len(self.enzyme_box.choices())
        self.enzyme_box.set_selected(self.enzyme_box.choices() if wanted else [])
        self._follow_enzymes()

    def _follow_enzymes(self) -> None:
        """Show on the tick what the list itself says: all, none, or some."""

        chosen = len(self.enzyme_box.selected())
        state = (
            Qt.CheckState.Checked
            if chosen and chosen == len(self.enzyme_box.choices())
            else Qt.CheckState.Unchecked
            if not chosen
            else Qt.CheckState.PartiallyChecked
        )
        blocked = self.all_enzymes.blockSignals(True)
        self.all_enzymes.setCheckState(state)
        self.all_enzymes.blockSignals(blocked)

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
        self.sitesFound.emit(self.marks())

    def marks(self) -> list[dict]:
        """The sites as the views mark them: named, and in base coordinates.

        The views are given the enzyme's name along with its bases because a
        blue block on its own says a site is there but not whose it is, and
        the name is the whole point of having scanned.
        """

        return [
            {
                "enzyme": str(row["enzyme"]),
                "start": int(row["recognition_start_0b"]),
                "end": int(row["recognition_end_0b"]),
            }
            for row in self._found
        ]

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

    # -- what the workbench tells it ---------------------------------------

    def set_model(self, model) -> None:
        self.model = model
        self.set_selection(None)
        self._sites = []
        self._enzymes = []
        self.enzyme_summary.setText("Not scanned yet.")
        self._fill_sites()

    def set_genetic_code(self, code: int) -> None:
        """The workbench's code, kept for whatever the panel reports with it."""

        self._code = int(code)

    def set_selection(self, selection: tuple[int, int] | None) -> None:
        """What the editor has selected. The panel reads it; it never sets it."""

        self._selection = selection
