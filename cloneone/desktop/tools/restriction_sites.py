"""Find Restriction Sites & Map as a native screen.

The sites, the map picture, the digest and the exported files all come from
``cloneone.services.restriction_mapping``, exactly as the web page builds them.
"""

from __future__ import annotations

from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QRadioButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    SECTION_HEADING_STYLE,
    ImageView,
    MetricRow,
    ResultTable,
)
from cloneone.security import guarded_operation
from cloneone.services.restriction_mapping import (
    available_enzymes,
    digest_sequence,
    enzyme_display_rows,
    enzyme_rows_csv,
    fragment_display_rows,
    fragment_rows_csv,
    restriction_map_png,
    scan_restriction_sites,
)

END_TYPES = (
    ("All end types", None),
    ("Blunt ends", "blunt"),
    ("5′ overhangs", "5' overhang"),
    ("3′ overhangs", "3' overhang"),
    ("Registry unknown", "unknown"),
)
SOURCES = ("Popular commercial enzymes", "All commercial enzymes", "Choose enzymes")
METHOD = (
    "<b>Evidence and coordinate notes</b><br>"
    "&bull; The whole sequence is mapped from 0 bp to its supplied length; site labels use "
    "separate lanes when sites are close together.<br>"
    "&bull; Methylation and activity cautions come from the commercial registry and are shown "
    "per enzyme; they are not applied automatically.<br>"
    "&bull; A digest is an exact calculation on the supplied sequence, not a prediction of "
    "reaction efficiency."
)


class RestrictionSitesScreen(ToolScreen):
    route = "restriction-sites"
    title = "Find Restriction Sites & Map"
    description = (
        "Search the commercial enzyme registry, map every selected restriction site across the "
        "whole sequence, and simulate an in-silico digest."
    )
    run_label = "Map selected enzymes"
    method_text = METHOD

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Enzymes and topology")
        self.map_name = QLineEdit()
        self.map_name.setMaxLength(120)
        group.add_row("Map name", self.map_name)

        self.end_type = QComboBox()
        for label, value in END_TYPES:
            self.end_type.addItem(label, value)
        self.end_type.currentIndexChanged.connect(lambda _index: self._fill_enzymes())
        group.add_row("Enzyme end type", self.end_type)

        self.source_buttons: dict[str, QRadioButton] = {}
        source_row = QWidget()
        source_layout = QHBoxLayout(source_row)
        source_layout.setContentsMargins(0, 0, 0, 0)
        for index, name in enumerate(SOURCES):
            button = QRadioButton(name)
            button.setChecked(index == 0)
            button.toggled.connect(lambda _checked: self._fill_enzymes())
            source_layout.addWidget(button)
            self.source_buttons[name] = button
        source_layout.addStretch(1)
        group.add_row("Enzyme list", source_row)

        self.enzyme_list = QListWidget()
        self.enzyme_list.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        self.enzyme_list.setMaximumHeight(150)
        self.enzyme_list.itemSelectionChanged.connect(self._update_ready)
        self.enzyme_caption = QLabel("")
        self.enzyme_caption.setObjectName("muted")
        self.enzyme_row_label = group.label_for(group.add_row("Enzymes", self.enzyme_list))
        group.add_widget(self.enzyme_caption)

        self.linear = QRadioButton("linear")
        self.circular = QRadioButton("circular")
        self.linear.setChecked(True)
        topology_row = QWidget()
        topology_layout = QHBoxLayout(topology_row)
        topology_layout.setContentsMargins(0, 0, 0, 0)
        topology_layout.addWidget(self.linear)
        topology_layout.addWidget(self.circular)
        topology_layout.addStretch(1)
        group.add_row("Sequence topology", topology_row)
        self._fill_enzymes()

    def _source(self) -> str:
        return next(name for name, button in self.source_buttons.items() if button.isChecked())

    def available_enzymes(self) -> tuple[str, ...]:
        return available_enzymes(
            self.end_type.currentData(),
            popular_only=self._source() == "Popular commercial enzymes",
        )

    def _fill_enzymes(self) -> None:
        available = self.available_enzymes()
        choosing = self._source() == "Choose enzymes"
        self.enzyme_list.setVisible(choosing)
        self.enzyme_row_label.setVisible(choosing)
        self.enzyme_list.blockSignals(True)
        self.enzyme_list.clear()
        if choosing:
            for name in available:
                self.enzyme_list.addItem(QListWidgetItem(name))
            for row in range(min(8, self.enzyme_list.count())):  # the web page's default
                self.enzyme_list.item(row).setSelected(True)
            self.enzyme_caption.setText("Select the enzymes to map.")
        else:
            self.enzyme_caption.setText(f"{len(available):,} enzyme(s) available in this preset.")
        self.enzyme_list.blockSignals(False)
        self._update_ready()

    def selected_enzymes(self) -> list[str]:
        if self._source() != "Choose enzymes":
            return list(self.available_enzymes())
        return [item.text() for item in self.enzyme_list.selectedItems()]

    def read_settings(self) -> dict:
        return {
            "enzymes": self.selected_enzymes(),
            "topology": "circular" if self.circular.isChecked() else "linear",
            "map_name": self.map_name.text().strip(),
        }

    # -- the input ---------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, "Restriction mapping runs on DNA.")
            return
        self.map_name.setText(document.name)
        (self.circular if str(document.topology) == "circular" else self.linear).setChecked(True)
        self._update_ready()

    def _update_ready(self) -> None:
        if self.document is None or self.document.molecule_type is not MoleculeType.DNA:
            return
        enzymes = self.selected_enzymes()
        self.run_bar.set_ready(bool(enzymes), "" if enzymes else "Select at least one enzyme.")

    # -- running -----------------------------------------------------------

    def running_text(self) -> str:
        return "Scanning the sequence for every selected site…"

    def run(self, document, settings):
        with guarded_operation("restriction_mapping", document.length):
            envelope = scan_restriction_sites(
                document, settings["enzymes"], topology=settings["topology"]
            )
        picture = restriction_map_png(
            document.length,
            envelope.results["site_rows"],
            topology=envelope.results["topology"],
            title=settings["map_name"] or document.name,
            dpi=600,
        )
        return {"envelope": envelope, "picture": picture}

    # -- results -----------------------------------------------------------

    def show_results(self, result) -> None:
        envelope = result["envelope"]
        counts = envelope.results["counts"]
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(
            [
                ("Enzymes", f"{counts['all']:,}"),
                ("Unique cutters", f"{counts['unique']:,}"),
                ("Multiple cutters", f"{counts['multiple']:,}"),
                ("Non-cutters", f"{counts['non_cutters']:,}"),
                ("Cut sites", f"{counts['sites']:,}"),
            ]
        )

        rows = envelope.results["enzyme_rows"]
        self.cutters_table = ResultTable(empty_text="No selected enzyme cuts this sequence.")
        self.add_result_section("Cutter enzymes", self.cutters_table, shown=True)
        self.cutters_table.show_rows(enzyme_display_rows([row for row in rows if row["count"]]))
        self.non_cutters_table = ResultTable(empty_text="Every selected enzyme cuts.")
        self.add_result_section("Non-cutter enzymes", self.non_cutters_table)
        self.non_cutters_table.show_rows(
            enzyme_display_rows([row for row in rows if not row["count"]])
        )

        self.map_view = ImageView()
        self.add_result_section("Complete sequence illustration", self.map_view, shown=True)
        self.map_view.show_png(result["picture"])

        self._digest_section(envelope)

        self.add_save_button(
            "Save enzyme site table as CSV to library",
            lambda: ToolOutput(
                data=enzyme_rows_csv(self.result["envelope"].results["enzyme_rows"]).encode(
                    "utf-8"
                ),
                file_name=f"{self.document.name}_restriction_enzymes.csv",
                mime="text/csv",
            ),
        )
        self.add_save_button(
            "Save restriction map as PNG to library",
            lambda: ToolOutput(
                data=self.result["picture"],
                file_name=f"{self.document.name}_restriction_map.png",
                mime="image/png",
            ),
        )

    def _titled(self, text: str, widget: QWidget) -> QWidget:
        holder = QWidget()
        layout = QVBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        caption = QLabel(text)
        caption.setStyleSheet(SECTION_HEADING_STYLE)
        layout.addWidget(caption)
        layout.addWidget(widget)
        return holder

    # -- the in-silico digest ----------------------------------------------

    def _digest_section(self, envelope) -> None:
        cutters = [row["enzyme"] for row in envelope.results["enzyme_rows"] if row["count"]]
        self.digest_box = QComboBox()
        self.digest_box.addItems(cutters)
        self.digest_button = QPushButton("Run in-silico digest")
        self.digest_button.clicked.connect(self._run_digest)
        row = QWidget()
        layout = QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(QLabel("Digest enzyme"))
        layout.addWidget(self.digest_box, 1)
        layout.addWidget(self.digest_button)
        digest_body = QWidget()
        digest_layout = QVBoxLayout(digest_body)
        digest_layout.setContentsMargins(0, 0, 0, 0)
        digest_layout.setSpacing(8)
        digest_layout.addWidget(row)
        self.add_result_section("In-silico digest", digest_body)
        self.digest_note = QLabel(
            "" if cutters else "Select at least one cutter before running an in-silico digest."
        )
        self.digest_note.setObjectName("muted")
        self.digest_note.setWordWrap(True)
        digest_layout.addWidget(self.digest_note)
        self.digest_table = ResultTable(empty_text="No digest has been run yet.")
        digest_layout.addWidget(self.digest_table)
        self.digest_box.setEnabled(bool(cutters))
        self.digest_button.setEnabled(bool(cutters))
        self.digest = None

    def _run_digest(self) -> None:
        envelope = self.result["envelope"]
        try:
            self.digest = digest_sequence(
                self.document,
                [self.digest_box.currentText()],
                topology=envelope.results["topology"],
            )
        except Exception as exc:  # noqa: BLE001 - the science's message is user-facing.
            self.notice.fail(str(exc))
            return
        fragments = self.digest.results["fragments"]
        self.digest_table.show_rows(fragment_display_rows(fragments))
        if self.digest.results["length_conserved"] and self.digest.results["reconstructed_exactly"]:
            self.digest_note.setText(
                f"Fragment conservation passed: "
                f"{self.digest.results['total_fragment_length']:,} bp across "
                f"{self.digest.results['fragment_count']} fragment(s)."
            )
        if "Save fragments as CSV to library" not in self._save_buttons:
            self.add_save_button(
                "Save fragments as CSV to library",
                lambda: ToolOutput(
                    data=fragment_rows_csv(self.digest.results["fragments"]).encode("utf-8"),
                    file_name=f"{self.document.name}_digest_fragments.csv",
                    mime="text/csv",
                ),
            )
