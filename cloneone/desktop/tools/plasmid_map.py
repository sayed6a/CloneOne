"""Illustrate Plasmid/Vector/Multiple CDS as a native screen.

The drawing, the feature edits and the exports come from
``cloneone.services.plasmid_mapping``, the same functions the web page calls.
"""

from __future__ import annotations

from PySide6.QtWidgets import (
    QCheckBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QRadioButton,
    QWidget,
)

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import EditableTable, SvgFigure
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.plasmid_mapping import (
    FEATURE_CATEGORIES,
    apply_feature_edits,
    build_plasmid_map,
    edits_from_editor_rows,
    feature_editor_rows,
    genbank_export,
    map_png,
    map_svg,
    normalise_features,
    restriction_overlay_features,
    restriction_sites_within_mcs,
)
from cloneone.services.restriction_mapping import POPULAR_ENZYMES, scan_restriction_sites

METHOD = (
    "<b>Evidence, coordinates and round-trip notes</b><br>"
    "&bull; Feature geometry is calculated from explicit intervals. Imported labels and "
    "qualifiers are source annotations, while manually added or edited features are marked in "
    "the export.<br>"
    "&bull; Restriction-site overlays are visual only. They are not written into the annotated "
    "GenBank unless converted to explicit user features.<br>"
    "&bull; Internal coordinates are 0-based half-open; the editor and the export use 1-based "
    "inclusive coordinates."
)


class PlasmidMapScreen(ToolScreen):
    route = "plasmid-map"
    title = "Illustrate Plasmid/Vector/Multiple CDS"
    description = (
        "Draw the loaded record as a circular or linear map, edit the features that are drawn, "
        "and export the illustration and the annotated GenBank."
    )
    run_label = "Draw the map"
    method_text = METHOD

    def __init__(self, store, item_id=None, parent=None):
        self.features: list[dict] = []
        self.edit_warnings: list[str] = []
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Map and source metadata")
        self.output_name = QLineEdit()
        self.output_name.setMaxLength(120)
        group.add_row("Illustration and output file name", self.output_name)

        self.linear = QRadioButton("linear")
        self.circular = QRadioButton("circular")
        self.linear.setChecked(True)
        topology_row = QWidget()
        topology_layout = QHBoxLayout(topology_row)
        topology_layout.setContentsMargins(0, 0, 0, 0)
        topology_layout.addWidget(self.linear)
        topology_layout.addWidget(self.circular)
        topology_layout.addStretch(1)
        group.add_row("Map topology", topology_row)

        self.annotation_note = QLabel("")
        self.annotation_note.setWordWrap(True)
        group.add_widget(self.annotation_note)

        sites = self.add_settings_group("3  Restriction sites for the MCS")
        sites.set_help(
            "Choose enzymes to calculate from the loaded DNA and add their recognition sites to "
            "the illustration."
        )
        self.enzyme_list = QListWidget()
        self.enzyme_list.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        self.enzyme_list.setMaximumHeight(130)
        self.enzyme_list.setMinimumWidth(360)
        for name in POPULAR_ENZYMES:
            self.enzyme_list.addItem(QListWidgetItem(name))
        self.enzyme_row = sites.add_stacked("Restriction enzymes to illustrate", self.enzyme_list)
        self.mcs_only = QCheckBox("Show selected sites only inside annotated MCS feature(s)")
        sites.add_widget(self.mcs_only)

        editor = self.add_settings_group("4  Feature editor")
        self.feature_table = EditableTable(
            editable=("Name", "Start (1-based)", "End (1-based inclusive)", "Color"),
            choices={"Category": FEATURE_CATEGORIES, "Direction": (-1, 0, 1)},
        )
        editor.add_widget(self.feature_table)
        self.apply_button = QPushButton("Apply feature edits")
        self.apply_button.clicked.connect(self._apply_edits)
        editor.add_widget(self.apply_button)
        self.editor_note = QLabel("")
        self.editor_note.setObjectName("muted")
        self.editor_note.setWordWrap(True)
        editor.add_widget(self.editor_note)

    def read_settings(self) -> dict:
        return {
            "topology": "circular" if self.circular.isChecked() else "linear",
            "name": self.output_name.text().strip()
            or (self.document.name if self.document else ""),
            "enzymes": [item.text() for item in self.enzyme_list.selectedItems()],
            "mcs_only": self.mcs_only.isChecked(),
            "features": list(self.features),
        }

    # -- the input ---------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, "A map is drawn from DNA.")
            return
        self.output_name.setText(document.name)
        (self.circular if str(document.topology) == "circular" else self.linear).setChecked(True)
        self.features = normalise_features(document)
        self.edit_warnings = []
        self.feature_table.show_rows(feature_editor_rows(self.features))
        self._follow_features()
        mcs = [feature for feature in self.features if feature.get("category") == "MCS"]
        self.mcs_only.setEnabled(bool(mcs))
        self.mcs_only.setChecked(bool(mcs))
        if document.features:
            self.annotation_note.setText(
                f"Source annotation metadata is present: {len(document.features)} feature(s) from "
                f"{document.source.format or 'the input record'}."
            )
        else:
            self.annotation_note.setText(
                "No source feature metadata is present. CloneOne will draw the DNA backbone; add "
                "features manually or import annotated GenBank/SnapGene data for biological labels."
            )
        self.run_bar.set_ready(True, "")

    def _apply_edits(self) -> None:
        if self.document is None:
            return
        try:
            self.features, warnings = apply_feature_edits(
                self.features,
                edits_from_editor_rows(self.feature_table.rows()),
                sequence_length=self.document.length,
            )
        except (ValueError, KeyError, TypeError) as exc:
            self.notice.fail(str(exc))
            return
        self.edit_warnings = list(warnings)
        self.feature_table.show_rows(feature_editor_rows(self.features))
        self.editor_note.setText(
            "\n".join(self.edit_warnings) if self.edit_warnings else "Feature edits applied."
        )

    def _follow_features(self) -> None:
        """With no feature there is nothing to edit, so say so and stand down."""

        has_features = bool(self.features)
        self.apply_button.setVisible(has_features)
        if not has_features:
            self.editor_note.setText(
                "This record carries no feature, so there is nothing to edit here. "
                "Import an annotated GenBank or SnapGene record to edit its features."
            )

    # -- running -----------------------------------------------------------

    def running_text(self) -> str:
        return "Drawing the map…"

    def run(self, document, settings):
        overlay: list[dict] = []
        if settings["enzymes"]:
            sites = scan_restriction_sites(
                document, settings["enzymes"], topology=settings["topology"]
            ).results["site_rows"]
            overlay = list(sites)
            if settings["mcs_only"]:
                overlay = restriction_sites_within_mcs(
                    overlay, settings["features"], sequence_length=document.length
                )
        drawn = settings["features"] + restriction_overlay_features(overlay)
        envelope = build_plasmid_map(
            document,
            features=drawn,
            topology=settings["topology"],
            edit_warnings=self.edit_warnings,
        )
        return {
            "envelope": envelope,
            "drawn": drawn,
            "overlay": overlay,
            "svg": map_svg(document, drawn, topology=settings["topology"], title=settings["name"]),
            "settings": settings,
        }

    # -- results -----------------------------------------------------------

    def show_results(self, result) -> None:
        settings = result["settings"]
        if result["overlay"]:
            note = QLabel(
                f"{len(result['overlay'])} matching site(s) are included in the illustration."
            )
            note.setObjectName("muted")
            self.add_result_widget(note)
        for warning in self.edit_warnings:
            self.notice.warn(warning)

        self.figure = SvgFigure()
        self.add_result_section("Sequence map", self.figure, shown=True)
        self.figure.show_svg(result["svg"])
        caption = QLabel(
            "Feature geometry is calculated from explicit intervals. Imported labels and "
            "qualifiers are source annotations, while manually added or edited features are "
            "marked in the export."
        )
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        self.add_result_widget(caption)

        self.dpi_300 = QRadioButton("300 dpi")
        self.dpi_600 = QRadioButton("600 dpi")
        self.dpi_300.setChecked(True)
        dpi_row = QWidget()
        dpi_layout = QHBoxLayout(dpi_row)
        dpi_layout.setContentsMargins(0, 0, 0, 0)
        dpi_layout.addWidget(QLabel("PNG resolution"))
        dpi_layout.addWidget(self.dpi_300)
        dpi_layout.addWidget(self.dpi_600)
        dpi_layout.addStretch(1)
        self.add_result_widget(dpi_row)

        stem = safe_export_stem(settings["name"], fallback="CloneOne_sequence_map")
        png_button = self.add_save_button(
            "Save plasmid map as PNG to library",
            lambda: self._png_output(stem),
        )
        # Double-clicking the figure presses that same button, for someone
        # who has just zoomed into the part of the map they wanted.
        self.figure.saveRequested.connect(png_button.click)
        self.add_save_button(
            "Save annotated plasmid map as GenBank to library",
            lambda: ToolOutput(
                data=genbank_export(
                    self.document,
                    self.features,
                    name=settings["name"],
                    topology=settings["topology"],
                ).encode("utf-8"),
                file_name=f"{stem}_annotated.gb",
                mime="text/plain",
            ),
        )

    def _png_output(self, stem: str) -> ToolOutput:
        settings = self.result["settings"]
        dpi = 600 if self.dpi_600.isChecked() else 300
        return ToolOutput(
            data=map_png(
                self.document,
                self.result["drawn"],
                topology=settings["topology"],
                dpi=dpi,
                title=settings["name"],
            ),
            file_name=f"{stem}_{settings['topology']}_{dpi}dpi.png",
            mime="image/png",
        )
