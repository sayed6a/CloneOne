"""Design and Generate Plasmid/Vector as a native screen.

Everything scientific is ``cloneone.services.plasmid_design``: the module
detection, the component rules, the deterministic validation and the exports.
CloneOne bundles no parts database, so every component is supplied by the
person — pasted here, or imported from an annotated file in their library.
"""

from __future__ import annotations

from copy import deepcopy

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.item_reader import read_item
from cloneone.desktop.tools.component_editor import ComponentEditor
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    Disclosure,
    FormGroup,
    MetricRow,
    NoticeBar,
    ResultTable,
    SvgFigure,
    plain_button,
)
from cloneone.legacy.enzyme_data import ENZYMES, TYPE_IIS, conventional_site_addition_names
from cloneone.security import guarded_operation
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.plasmid_design import (
    ASSEMBLY_METHODS,
    CARGO_MODES,
    DESIGN_MODES,
    DESIGN_PURPOSES,
    HOST_CATEGORIES,
    ORIENTATION_LABELS,
    PART_CATEGORIES,
    PROMOTER_SYSTEMS,
    TOPOLOGY_LABELS,
    assemble_plasmid,
    compatible_vector_types,
    component_from_detected_module,
    component_supports_host,
    custom_component,
    design_fasta,
    design_issue_rows,
    design_json,
    design_metrics,
    detect_plasmid_modules,
    detected_module_rows,
    intended_component_host,
    mcs_is_required,
    missing_design_requirements,
    module_host_role,
    normalized_plasmid_features,
    preferred_vector_type,
    source_manifest,
    source_manifest_rows,
)
from cloneone.services.plasmid_mapping import feature_table_csv, genbank_export, map_svg

METHOD = (
    "<b>Design rules and limitations</b><br>"
    "&bull; Detected modules are derived from user-supplied feature types, labels, qualifiers and "
    "coordinates. Host hints are heuristic. CloneOne does not provide a bundled vector/parts "
    "database, verify sequence identity, or establish propagation, expression, delivery or "
    "biosafety.<br>"
    "&bull; The literature supports keeping propagation origins, selection systems, expression "
    "control, T-DNA borders and trans-acting factors distinct; it does not turn a familiar "
    "feature label into experimental verification."
)
SCOPE_WARNING = (
    "This is an in-silico assembly specification, not proof of expression, safety, stability, "
    "licence, regulatory suitability or experimental success. Use only sequences you are "
    "authorized to process."
)
HOST_NOTE = (
    "CloneOne does not bundle vector or biological-part sequences. Host and vector-type choices "
    "configure validation rules only; they do not select biological material."
)
SOURCE_NOTE = (
    "CloneOne reads labels, feature types and qualifiers from the supplied records. It does not "
    "query a bundled plasmid database or prove that a familiar label is biologically correct."
)
BACKBONE_NOTE = (
    "Open a backbone you are authorized to use. CloneOne does not verify its identity, ownership, "
    "licensing, annotation or experimental suitability."
)
ORDER_NOTE = (
    "Modules are carried into the design in the order shown. Rename or reverse-complement an "
    "imported module explicitly; its source sequence is never changed in place."
)
NO_MODULES = (
    "No selectable origin, marker, promoter, terminator, MCS, CDS or other supported module was "
    "identified in the supplied annotations. Add verified modules in Manual assembly."
)
NOT_DNA = "A plasmid design starts from a DNA backbone."
MCS_NOT_NEEDED = (
    "{} makes its own junctions, so no multiple cloning site is required and none is added. "
    "Tick the box below only if you want a cloning site built into the vector for later use."
)
BLOCKED_BY_ERRORS = (
    "This design is blocked by validation errors. Draft exports remain available for review, but "
    "tool hand-offs are disabled until the errors are corrected."
)
NO_ISSUES = (
    "No rule-based validation issue was detected. Experimental validation is still required."
)
CARRY = "Carry into design"
LEAVE = "Leave out"
HANDOFFS = (
    ("Illustrate Plasmid/Vector/Multiple CDS", "plasmid-map"),
    ("Find Restriction Sites & Map", "restriction-sites"),
    ("Design Primers", "primer-design"),
)


class PlasmidDesignScreen(ToolScreen):
    route = "plasmid-design"
    title = "Design and Generate Plasmid/Vector"
    description = (
        "Create a host- and purpose-aware draft in Guided default mode, or explicitly order every "
        "component in Manual mode. CloneOne contains no biological-parts database and never "
        "supplies or chooses a backbone or component sequence."
    )
    run_label = "Assemble and validate design"
    method_text = METHOD
    input_title = "1  User-supplied propagation backbone"

    def __init__(self, store, item_id=None, parent=None):
        self._normalized = None
        self.import_errors: list[str] = []
        self.extra_sources: list = []
        self.extra_names: list[str] = []
        self.modules: list[dict] = []
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        # Its own bar: the notice bar is cleared whenever an item is loaded.
        self.scope_bar = NoticeBar()
        self._settings_layout.addWidget(self.scope_bar)
        self.scope_bar.warn(SCOPE_WARNING)
        self._build_purpose_group()
        self._build_sources_group()
        self._build_specification_group()
        self._build_guided_group()
        self._build_manual_group()
        self._follow_mode()

    def _build_purpose_group(self) -> None:
        group = self.add_settings_group("2  Purpose, hosts and topology")
        self.mode_box = QComboBox()
        for mode in DESIGN_MODES:
            self.mode_box.addItem(mode, mode)
        self.mode_box.currentIndexChanged.connect(lambda _index: self._follow_mode())

        self.purpose_box = QComboBox()
        for purpose in DESIGN_PURPOSES:
            self.purpose_box.addItem(purpose, purpose)
        self.purpose_box.currentIndexChanged.connect(lambda _index: self._follow_hosts())
        group.add_pair(("Design mode", self.mode_box), ("Design purpose", self.purpose_box))

        self.propagation_box = QComboBox()
        self.expression_box = QComboBox()
        for box in (self.propagation_box, self.expression_box):
            for host in HOST_CATEGORIES:
                box.addItem(host, host)
            box.currentIndexChanged.connect(lambda _index: self._follow_hosts())
        group.add_pair(
            ("Propagation host", self.propagation_box),
            ("Expression/final host", self.expression_box),
        )

        self.topology_box = QComboBox()
        for label in TOPOLOGY_LABELS:
            self.topology_box.addItem(label, label)

        self.vector_box = QComboBox()
        self.vector_box.currentIndexChanged.connect(lambda _index: self._refresh())
        group.add_pair(
            ("Final topology", self.topology_box),
            ("Compatible vector type", self.vector_box),
        )

        group.set_help(HOST_NOTE)
        self._follow_hosts()

    def _build_sources_group(self) -> None:
        group = self.add_settings_group("3  Detected modules")
        self.sources_group = group

        self.source_list = QListWidget()
        self.source_list.setMaximumHeight(64)
        group.add_widget(self.source_list)
        row = QWidget()
        buttons = QHBoxLayout(row)
        buttons.setContentsMargins(0, 0, 0, 0)
        self.add_source_button = QPushButton("Add another annotated record…")
        self.add_source_button.clicked.connect(self._choose_source)
        self.clear_sources_button = QPushButton("Clear added records")
        self.clear_sources_button.clicked.connect(self._clear_sources)
        buttons.addWidget(self.add_source_button)
        buttons.addWidget(self.clear_sources_button)
        buttons.addStretch(1)
        group.add_widget(row)

        self.sources_table = ResultTable(empty_text="No record has been read yet.")
        self.sources_table.fit_to_rows(8)
        group.add_widget(self.sources_table)

        # The chooser below says the same thing when nothing was detected, so
        # this table stays out of the way until there is something in it.
        self.modules_table = ResultTable(empty_text="")
        self.modules_table.fit_to_rows(8)
        self.modules_table.hide()
        group.add_widget(self.modules_table)
        self.module_choices = ModuleChooser()
        self.module_choices.changed.connect(self._refresh)
        group.add_widget(self.module_choices)
        group.set_help(f"{SOURCE_NOTE}<br><br>{BACKBONE_NOTE}<br><br>{ORDER_NOTE}")

    def _build_specification_group(self) -> None:
        group = self.add_settings_group("4  Assembly specification")
        self.name_field = QLineEdit()
        group.add_row("Design and output file name", self.name_field)
        self.position_spin = QSpinBox()
        self.position_spin.setRange(0, 1)
        group.add_row("Insertion boundary (0-based)", self.position_spin)
        self.position_note = QLabel("")
        self.position_note.setObjectName("muted")
        self.position_note.setWordWrap(True)
        group.add_widget(self.position_note)

        self.assembly_box = QComboBox()
        for method in ASSEMBLY_METHODS:
            self.assembly_box.addItem(method, method)
        self.assembly_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        group.add_row("Assembly method", self.assembly_box)

        self.overlap_spin = QSpinBox()
        self.overlap_spin.setRange(15, 80)
        self.overlap_spin.setValue(25)
        self.overlap_row = group.add_row("Planned homology overlap (bp)", self.overlap_spin)
        self.overlap_label = group.label_for(self.overlap_spin)

        self.type_iis_box = QComboBox()
        for enzyme in TYPE_IIS:
            self.type_iis_box.addItem(enzyme, enzyme)
        self.type_iis_row = group.add_row("Type IIS enzyme", self.type_iis_box)
        self.type_iis_label = group.label_for(self.type_iis_box)

        self.method_note = group.help_note
        self._follow_method()

    def _build_guided_group(self) -> None:
        self.guided_group = FormGroup("5  Guided components")
        self._settings_layout.addWidget(self.guided_group)
        self.editors: dict[str, ComponentEditor] = {}

        self.add_selection_check = QCheckBox("Add a separate final-host selection cassette")
        self.add_selection_check.setToolTip(
            "Use only when selection in the final host is distinct from bacterial backbone "
            "propagation."
        )
        self.add_selection_check.toggled.connect(lambda _on: self._refresh())
        self.guided_group.add_widget(self.add_selection_check)
        self.external_selection_check = QCheckBox("Target-host selection is provided externally")
        self.external_selection_check.setToolTip(
            "Use this only when selection is supplied by the host system or an explicitly "
            "documented external process."
        )
        self.external_selection_check.toggled.connect(lambda _on: self._refresh())
        self.guided_group.add_widget(self.external_selection_check)
        for key, label, category in (
            ("selection_promoter", "Selection promoter", "promoter"),
            ("selection_marker", "Selection marker", "marker"),
            ("selection_terminator", "Selection terminator", "terminator"),
        ):
            self._add_editor(key, label, category, required=True)

        self.promoter_system_box = QComboBox()
        for system in PROMOTER_SYSTEMS:
            self.promoter_system_box.addItem(system, system)
        self.promoter_system_box.currentIndexChanged.connect(lambda _index: self._refresh())
        self.guided_group.add_row("Promoter system", self.promoter_system_box)
        self.t7_check = QCheckBox("The selected expression host/system provides T7 RNA polymerase")
        self.t7_check.toggled.connect(lambda _on: self._refresh())
        self.guided_group.add_widget(self.t7_check)

        self._add_editor("goi_promoter", "GOI promoter/operator", "promoter", required=True)

        self.cargo_box = QComboBox()
        for mode in CARGO_MODES:
            self.cargo_box.addItem(mode, mode)
        self.cargo_box.currentIndexChanged.connect(lambda _index: self._refresh())
        self.guided_group.add_row("Cargo region", self.cargo_box)

        # Only a plan that cuts into a polylinker has to have one. For Gibson,
        # Golden Gate or another explicit assembly a cloning site is something
        # to ask for, so nothing is built into the construct unasked.
        self.mcs_note = QLabel("")
        self.mcs_note.setObjectName("muted")
        self.mcs_note.setWordWrap(True)
        self.guided_group.add_widget(self.mcs_note)
        self.add_mcs_check = QCheckBox(
            "Also build in a multiple cloning site, for cloning into this vector later"
        )
        self.add_mcs_check.toggled.connect(lambda _on: self._refresh())
        self.guided_group.add_widget(self.add_mcs_check)

        self.mcs_list = QListWidget()
        self.mcs_list.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
        self.mcs_list.setMaximumHeight(86)
        common = tuple(conventional_site_addition_names())
        preferred = {"EcoRI", "BamHI", "HindIII", "XhoI", "PstI"}
        for name in common:
            self.mcs_list.addItem(name)
        for row in range(self.mcs_list.count()):
            if self.mcs_list.item(row).text() in preferred:
                self.mcs_list.item(row).setSelected(True)
        self.mcs_list.itemSelectionChanged.connect(self._refresh)
        self.mcs_row = self.guided_group.add_row("MCS enzymes", self.mcs_list)
        self.mcs_label = self.guided_group.label_for(self.mcs_list)
        self.require_five_check = QCheckBox(
            "Require at least five distinct MCS sites (optional preference)"
        )
        self.require_five_check.toggled.connect(lambda _on: self._refresh())
        self.guided_group.add_widget(self.require_five_check)
        self.spacer_field = QLineEdit("GCTAGCTA")
        self.spacer_field.setToolTip(
            "This is a non-coding DNA spacer, not a peptide linker. Eight bases is a preference, "
            "not a universal rule."
        )
        self.spacer_row = self.guided_group.add_row("DNA spacer between sites", self.spacer_field)
        self.spacer_label = self.guided_group.label_for(self.spacer_field)
        self.mcs_in_frame_check = QCheckBox(
            "The MCS is intended to remain in frame in a translated fusion"
        )
        self.guided_group.add_widget(self.mcs_in_frame_check)

        self._add_editor(
            "assembly_linker",
            "Assembly linker / DNA spacer",
            "linker",
            required=True,
            note=(
                "This is a user-supplied DNA junction sequence. It is placed before an optional "
                "CDS; it is not a protein-property calculation or an automatically generated "
                "biological part."
            ),
        )
        self._add_editor("goi", "Gene of interest", "CDS", required=False)
        self._add_editor(
            "translation_initiation", "Translation-initiation context", "RBS/Kozak", required=True
        )
        self.n_terminal_section = Disclosure("Optional N-terminal signal, tag or protein linker")
        self.guided_group.add_widget(self.n_terminal_section)
        for key, label, category in (
            ("signal_peptide", "Signal peptide", "signal peptide"),
            ("purification_tag", "Purification tag", "purification tag"),
            ("solubility_fusion", "Solubility fusion", "solubility fusion"),
            ("protein_linker", "Protein linker", "protein linker"),
        ):
            self._add_editor(key, label, category, required=False, into=self.n_terminal_section)
        self.c_terminal_section = Disclosure("Optional C-terminal tag or protein linker")
        self.guided_group.add_widget(self.c_terminal_section)
        for key, label, category in (
            ("c_terminal_linker", "C-terminal protein linker", "protein linker"),
            ("c_terminal_tag", "C-terminal tag", "purification tag"),
        ):
            self._add_editor(key, label, category, required=False, into=self.c_terminal_section)
        self._add_editor("goi_terminator", "Transcription terminator", "terminator", required=True)
        self.spacer_section = Disclosure("Optional inter-cassette DNA spacer")
        self.guided_group.add_widget(self.spacer_section)
        self._add_editor(
            "inter_cassette_spacer",
            "Inter-cassette DNA spacer",
            "DNA spacer",
            required=False,
            into=self.spacer_section,
            note=(
                "Use only at a defined cassette junction. CloneOne does not automatically flank "
                "the replication origin with this spacer."
            ),
        )

        self.guided_notes = QLabel("")
        self.guided_notes.setWordWrap(True)
        self.guided_notes.setStyleSheet("font-size: 12px;")
        self.guided_group.add_widget(self.guided_notes)

    def _add_editor(
        self,
        key: str,
        label: str,
        category: str,
        *,
        required: bool,
        note: str = "",
        into=None,
    ) -> ComponentEditor:
        editor = ComponentEditor(label=label, category=category, required=required, note=note)
        editor.changed.connect(self._refresh)
        (into or self.guided_group).add_widget(editor)
        self.editors[key] = editor
        return editor

    def _build_manual_group(self) -> None:
        self.manual_group = FormGroup("5  Manual components")
        self._settings_layout.addWidget(self.manual_group)
        caption = QLabel(
            "Components are assembled in the order shown. CloneOne contains no bundled part "
            "records."
        )
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        self.manual_group.add_widget(caption)
        self.manual_count = QSpinBox()
        self.manual_count.setRange(1, 12)
        self.manual_count.valueChanged.connect(lambda _value: self._follow_manual_count())
        self.manual_group.add_row("Number of user-supplied components", self.manual_count)
        # The rows are built as they are asked for: twelve DNA boxes up front
        # would cost more to open the screen than the whole design calculation.
        self.manual_rows: list[ManualComponentRow] = []
        self._follow_manual_count()

    # -- the settings react ------------------------------------------------

    def _follow_mode(self) -> None:
        guided = self.design_mode() == "Guided default"
        self.guided_group.setVisible(guided)
        self.manual_group.setVisible(not guided)
        self._refresh()

    def _follow_hosts(self) -> None:
        options = compatible_vector_types(self.expression_host())
        wanted = preferred_vector_type(self.purpose(), options)
        self.vector_box.blockSignals(True)
        self.vector_box.clear()
        for option in options:
            self.vector_box.addItem(option, option)
        self.vector_box.setCurrentIndex(options.index(wanted))
        self.vector_box.blockSignals(False)
        self._refresh()

    def _follow_method(self) -> None:
        method = self.assembly_method()
        for widget in (self.overlap_row, self.overlap_label):
            widget.setVisible(method == "Gibson Assembly")
        for widget in (self.type_iis_row, self.type_iis_label):
            widget.setVisible(method == "Golden Gate")
        self.method_note.setText(
            {
                "Gibson Assembly": (
                    "Homology overlaps are DNA assembly junctions; they are not protein linkers."
                ),
                "Golden Gate": (
                    "Fusion overhangs must be unique, directional and checked against every part; "
                    "internal Type IIS sites require domestication or another plan."
                ),
                "Restriction / MCS": (
                    "Recognition sites must be unique where required and absent from protected "
                    "internal sequences."
                ),
            }.get(method, "")
        )
        self.method_note.setVisible(bool(self.method_note.text()))
        self._refresh()

    def _follow_manual_count(self) -> None:
        wanted = self.manual_count.value()
        while len(self.manual_rows) < wanted:
            row = ManualComponentRow(len(self.manual_rows) + 1)
            row.changed.connect(self._refresh)
            self.manual_group.add_widget(row)
            self.manual_rows.append(row)
        for index, row in enumerate(self.manual_rows):
            row.setVisible(index < wanted)
        self._refresh()

    # -- what the settings say ---------------------------------------------

    def design_mode(self) -> str:
        return str(self.mode_box.currentData())

    def purpose(self) -> str:
        return str(self.purpose_box.currentData())

    def propagation_host(self) -> str:
        return str(self.propagation_box.currentData())

    def expression_host(self) -> str:
        return str(self.expression_box.currentData())

    def vector_type(self) -> str:
        return str(self.vector_box.currentData() or "")

    def topology(self) -> str:
        return "circular" if self.topology_box.currentData() == "Circular plasmid" else "linear"

    def assembly_method(self) -> str:
        return str(self.assembly_box.currentData())

    def cargo_mode(self) -> str:
        return str(self.cargo_box.currentData())

    def mcs_enzymes(self) -> list[str]:
        return [item.text() for item in self.mcs_list.selectedItems()]

    def mcs_required(self) -> bool:
        """Whether this plan has to carry a multiple cloning site."""

        return mcs_is_required(self.assembly_method(), self.cargo_mode())

    def defines_mcs(self, categories: set[str]) -> bool:
        """Whether this screen is building the cloning site itself.

        Not when the backbone already carries one, and not when the method
        makes its own junctions and nobody has asked for one.
        """

        if "MCS/assembly" in categories:
            return False
        return self.mcs_required() or self.add_mcs_check.isChecked()

    # -- the backbone and the other supplied records -----------------------

    def on_item_loaded(self, document) -> None:
        self._normalized = None
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, NOT_DNA)
            return
        self.position_spin.setRange(0, document.length)
        boundary, where = self._opening_boundary()
        self.position_spin.setValue(boundary)
        self.position_note.setText(where)
        self.name_field.setText(f"{document.name}_design")
        self._read_modules()

    def _opening_boundary(self) -> tuple[int, str]:
        """Where to open the backbone by default, and a line saying why.

        A cassette has to land inside the backbone's own expression context: a
        gene inserted at the end of the molecule sits downstream of the
        backbone's terminator, with no promoter in front of it and nothing to
        end its transcript, which this tool's own validation then refuses. So
        the default is the backbone's cloning site, and the end of the molecule
        only when the backbone has no cassette to speak of.
        """

        document = self.document
        if document is None:
            return 0, ""
        backbone = self.normalized_backbone()
        features = list(getattr(backbone, "features", None) or [])

        def spans(category: str) -> list[tuple[int, int]]:
            found = []
            for feature in features:
                if str(feature.get("category") or "") != category:
                    continue
                try:
                    start, end = int(feature.get("start")), int(feature.get("end"))
                except (TypeError, ValueError):
                    continue
                if 0 <= start < end <= document.length:
                    found.append((start, end))
            return sorted(found)

        mcs = spans("MCS/assembly")
        if mcs:
            return mcs[0][0], "Opened at the backbone's multiple cloning site."
        terminators = spans("terminator")
        upstream = spans("promoter") + spans("RBS/Kozak")
        if terminators and upstream:
            last_terminator_start = terminators[-1][0]
            before = [end for _start, end in upstream if end <= last_terminator_start]
            if before:
                return max(before), (
                    "Opened between the backbone's promoter and its terminator."
                )
        return document.length, (
            "Opened at the end of the molecule: this backbone annotates no cloning site."
        )

    def _choose_source(self) -> None:
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store, title="Choose another annotated record", parent=self.window()
        )
        self._source_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            record = self.store.index.get(dialog.chosen_id)
            if record is None:
                return
            content = read_item(self.store.item_path(record.rel_path))
            if content.error or not content.documents:
                self.notice.fail(content.error or "CloneOne found no sequence record in that file.")
                return
            document = content.documents[0]
            if document.molecule_type is not MoleculeType.DNA:
                self.notice.fail("A design source must be a DNA record.")
                return
            self.extra_sources.append(document)
            self.extra_names.append(record.name)
            self.source_list.addItem(f"{record.name} · {document.length:,} bp")
            self._read_modules()

        dialog.finished.connect(chosen)
        dialog.open()

    def _clear_sources(self) -> None:
        self.extra_sources = []
        self.extra_names = []
        self.source_list.clear()
        self._read_modules()

    def on_reset(self) -> None:
        """The records carried in beside the backbone go with the reset."""

        self._clear_sources()

    def source_documents(self) -> list:
        if self.document is None:
            return []
        documents = [self.document, *self.extra_sources]
        seen: set[str] = set()
        unique = []
        for document in documents:
            if document.record_id in seen:
                continue
            seen.add(document.record_id)
            unique.append(document)
        return unique

    def source_names(self) -> dict[str, str]:
        documents = self.source_documents()
        names = {document.record_id: document.name for document in documents}
        for document, name in zip(self.extra_sources, self.extra_names, strict=False):
            names[document.record_id] = name
        return names

    def _read_modules(self) -> None:
        documents = self.source_documents()
        names = self.source_names()
        self.sources_table.show_rows(source_manifest_rows(documents, names))
        self.modules = []
        for document in documents:
            for module in detect_plasmid_modules(document):
                item = dict(module)
                item["source_name"] = names.get(document.record_id, document.name)
                self.modules.append(item)
        module_rows = detected_module_rows(self.modules)
        self.modules_table.show_rows(module_rows)
        self.modules_table.setVisible(bool(module_rows))
        self.module_choices.show_modules(self.modules)
        self._refresh()

    def selected_modules(self) -> list[dict]:
        """The imported modules to carry, in the order the chooser lists them."""

        chosen = self.module_choices.chosen()
        by_id = {module["module_id"]: module for module in self.modules}
        selected = []
        for module_id, name, orientation in chosen:
            module = dict(by_id[module_id])
            module["label"] = name or module["label"]
            module["assembly_orientation"] = (
                "reverse" if orientation == "Reverse-complement" else "forward"
            )
            selected.append(module)
        return selected

    def imported_components(self) -> list:
        """The selected modules that come from a record other than the backbone."""

        components = []
        self.import_errors: list[str] = []
        documents = {document.record_id: document for document in self.source_documents()}
        for module in self.selected_modules():
            if self.document is None or module["source_record_id"] == self.document.record_id:
                # Already in the backbone: it is validated, not inserted again.
                continue
            source = documents.get(module["source_record_id"])
            if source is None:
                continue
            host = module_host_role(
                module,
                propagation_host=self.propagation_host(),
                expression_host=self.expression_host(),
            )
            try:
                components.append(
                    component_from_detected_module(
                        source,
                        module,
                        host=host,
                        name=module["label"],
                        orientation=module.get("assembly_orientation", "forward"),
                    )
                )
            except ValueError as exc:
                self.import_errors.append(f"Could not import {module['label']}: {exc}")
        return components

    def normalized_backbone(self):
        """The backbone with its features normalised, kept for the whole session.

        Every keystroke re-checks the design, so this is computed once per
        loaded record instead of on each check.
        """

        if getattr(self, "_normalized", None) is None and self.document is not None:
            normalized = deepcopy(self.document)
            normalized.features = normalized_plasmid_features(self.document)
            self._normalized = normalized
        return self._normalized

    # -- gathering the components ------------------------------------------

    def guided_components(self) -> tuple[list, list[str], dict]:
        """The guided components, what still blocks the run, and the context."""

        host = self.expression_host()
        propagation = self.propagation_host()
        backbone = self.normalized_backbone()
        components = list(self.imported_components())
        blockers: list[str] = list(self.import_errors)
        context: dict = {
            "design_mode": "Guided default",
            "assembly_method": self.assembly_method(),
            "require_mcs": self.mcs_required(),
            "require_linker": self.vector_type() == "Expression plasmid",
        }
        categories = {str(feature.get("category") or "") for feature in backbone.features}
        categories.update(str(component.category) for component in components)

        for component in components:
            intended = intended_component_host(
                component, propagation_host=propagation, expression_host=host
            )
            if not component_supports_host(component, intended):
                blockers.append(
                    f"{component.name} is annotated for {', '.join(component.hosts)}, not the "
                    f"intended {intended} host. Select a compatible module before proceeding."
                )
        if propagation != host:
            origins = sum(
                str(feature.get("category") or "") == "origin" for feature in backbone.features
            ) + sum(component.category == "origin" for component in components)
            if origins < 2:
                blockers.append(
                    "Two different host roles are selected. Add a compatible origin for each host "
                    "before proceeding."
                )
        if "origin" not in categories:
            blockers.append(
                f"No propagation origin is available for {propagation}. Add a user-supplied origin "
                "module before proceeding."
            )
        if "marker" not in categories:
            blockers.append(
                f"No propagation selection marker is available for {propagation}. Add a "
                "user-supplied marker module before proceeding."
            )

        target_selection_required = propagation != host and host != "Bacterium"
        context["target_selection_required"] = target_selection_required
        context["external_selection"] = self.external_selection_check.isChecked()
        selection_marker_present = False
        if self.add_selection_check.isChecked():
            for key in ("selection_promoter", "selection_marker", "selection_terminator"):
                component = self._component(key, host, blockers)
                if component is not None:
                    components.append(component)
                    selection_marker_present |= component.category == "marker"
        context["target_selection_present"] = selection_marker_present
        if (
            target_selection_required
            and not self.external_selection_check.isChecked()
            and not self.add_selection_check.isChecked()
        ):
            blockers.append(
                f"{host} expression requires an explicit target-host selection marker, or mark "
                "selection as external."
            )

        context["promoter_system"] = str(self.promoter_system_box.currentData())
        if context["promoter_system"] == "T7":
            context["t7_rna_polymerase_available"] = self.t7_check.isChecked()
            if not self.t7_check.isChecked():
                blockers.append(
                    "A T7 promoter requires a compatible T7 RNA-polymerase source; the draft is "
                    "blocked until confirmed."
                )
        if "promoter" not in categories:
            component = self._component("goi_promoter", host, blockers)
            if component is not None:
                components.append(component)

        context["cargo_mode"] = self.cargo_mode()
        needs_mcs = self.mcs_required()
        context["require_mcs"] = needs_mcs
        define_mcs = self.defines_mcs(categories)
        if define_mcs:
            enzymes = self.mcs_enzymes()
            if not enzymes and needs_mcs:
                blockers.append(
                    "Select at least one distinct MCS site or select an annotated acceptor region."
                )
            if enzymes and self.require_five_check.isChecked() and len(enzymes) < 5:
                blockers.append(
                    "Select at least five distinct sites or turn off the five-site preference."
                )
            context["mcs_in_frame"] = self.mcs_in_frame_check.isChecked()
            if enzymes:
                spacer = self.spacer_field.text()
                components.append(
                    custom_component(
                        name="Multiple cloning site",
                        category="MCS/assembly",
                        sequence=spacer.join(str(ENZYMES[name]["site"]) for name in enzymes),
                        hosts=(host,),
                        source="user-selected commercial restriction-enzyme registry",
                    )
                )
                context["mcs_enzymes"] = list(enzymes)
                context["mcs_spacer_length"] = len(spacer.strip())

        needs_linker = not any(category in categories for category in ("linker", "DNA spacer"))
        if needs_linker:
            component = self._component("assembly_linker", host, blockers)
            if component is not None:
                components.append(component)

        goi = None
        if self.cargo_mode() == "GOI coding sequence":
            goi = self._component("goi", host, blockers)
        if goi is not None:
            context["require_cds"] = True
            initiation = self._component("translation_initiation", host, blockers)
            if initiation is not None:
                components.append(initiation)
            # The translation-initiation context stays immediately upstream of the GOI.
            components.append(goi)
        elif self.cargo_mode() == "GOI coding sequence":
            context["require_cds"] = False
        else:
            context["require_cds"] = False
            context["require_mcs"] = True

        for key in (
            "signal_peptide",
            "purification_tag",
            "solubility_fusion",
            "protein_linker",
            "c_terminal_linker",
            "c_terminal_tag",
        ):
            component = self._component(key, host, blockers)
            if component is not None:
                components.append(component)

        terminator_category = "polyA" if host != "Bacterium" else "terminator"
        has_terminator = terminator_category in categories or (
            terminator_category == "polyA" and "terminator" in categories
        )
        if not has_terminator:
            editor = self.editors["goi_terminator"]
            editor.category = terminator_category
            component = self._component("goi_terminator", host, blockers)
            if component is not None:
                components.append(component)

        component = self._component("inter_cassette_spacer", host, blockers)
        if component is not None:
            components.append(component)
        return components, blockers, context

    def _component(self, key: str, host: str, blockers: list[str]):
        editor = self.editors[key]
        try:
            component = editor.component(host=host)
        except ValueError as exc:
            blockers.append(f"{editor.label}: {exc}")
            return None
        if component is None and editor.required and editor.isVisibleTo(self.guided_group):
            blockers.append(f"{editor.label} is required for this design.")
        return component

    def manual_components(self) -> tuple[list, list[str]]:
        components = []
        blockers: list[str] = []
        host = self.expression_host()
        for row in self.manual_rows[: self.manual_count.value()]:
            try:
                component = row.component(host=host)
            except ValueError as exc:
                blockers.append(f"Component {row.number}: {exc}")
                continue
            if component is None:
                blockers.append(f"Component {row.number} needs a name and a DNA sequence.")
                continue
            components.append(component)
        return components, blockers

    # -- the run gate ------------------------------------------------------

    def _refresh(self) -> None:
        """Say what is still missing, and let the run start only when nothing is."""

        if self.document is None or self.document.molecule_type is not MoleculeType.DNA:
            return
        self._follow_guided_visibility()
        blockers = self.blockers()
        self.run_bar.set_ready(not blockers, blockers[0] if blockers else "")
        if hasattr(self, "guided_notes"):
            self.guided_notes.setText("\n".join(f"• {text}" for text in blockers))
            # Not isVisible(): a screen that has never been shown reports False
            # for every widget in it, including the ones it is about to show.
            self.guided_notes.setVisible(bool(blockers) and self.design_mode() == "Guided default")

    def _follow_guided_visibility(self) -> None:
        """Show only the components this design still needs supplied."""

        backbone = self.normalized_backbone()
        categories = {str(feature.get("category") or "") for feature in backbone.features}
        categories.update(str(component.category) for component in self.imported_components())
        host = self.expression_host()

        selection = self.add_selection_check.isChecked()
        for key in ("selection_promoter", "selection_marker", "selection_terminator"):
            self.editors[key].setVisible(selection)
        self.t7_check.setVisible(str(self.promoter_system_box.currentData()) == "T7")
        self.editors["goi_promoter"].setVisible("promoter" not in categories)

        needs_mcs = self.mcs_required()
        define_mcs = self.defines_mcs(categories)
        # The tick is the way in when the method does not need a cloning site:
        # it is offered only where one could be built and is not needed.
        self.add_mcs_check.setVisible(not needs_mcs and "MCS/assembly" not in categories)
        self.mcs_note.setText("" if needs_mcs else MCS_NOT_NEEDED.format(self.assembly_method()))
        self.mcs_note.setVisible(bool(self.mcs_note.text()))
        for widget in (
            self.mcs_row,
            self.mcs_label,
            self.spacer_row,
            self.spacer_label,
            self.require_five_check,
            self.mcs_in_frame_check,
        ):
            widget.setVisible(define_mcs)

        self.editors["assembly_linker"].setVisible(
            not any(category in categories for category in ("linker", "DNA spacer"))
        )
        goi_wanted = self.cargo_mode() == "GOI coding sequence"
        self.editors["goi"].setVisible(goi_wanted)
        self.editors["translation_initiation"].setVisible(
            goi_wanted and not self.editors["goi"].is_empty()
        )
        self.editors["translation_initiation"].title_label.setText(
            ("RBS" if host == "Bacterium" else "Kozak/translation-initiation context")
            + " (required)"
        )
        terminator_category = "polyA" if host != "Bacterium" else "terminator"
        has_terminator = terminator_category in categories or (
            terminator_category == "polyA" and "terminator" in categories
        )
        self.editors["goi_terminator"].setVisible(not has_terminator)
        self.editors["goi_terminator"].title_label.setText(
            ("Terminator/polyA" if host != "Bacterium" else "Transcription terminator")
            + " (required)"
        )

    def blockers(self) -> list[str]:
        """Everything that still stops this design from being assembled."""

        if self.document is None:
            return ["Open a DNA backbone from your library first."]
        if self.design_mode() == "Guided default":
            _components, blockers, _context = self.guided_components()
            return blockers
        components, blockers = self.manual_components()
        imported = self.imported_components()
        blockers = [*self.import_errors, *blockers]
        missing = missing_design_requirements(
            self.normalized_backbone(),
            [*imported, *components],
            vector_type=self.vector_type(),
            propagation_host=self.propagation_host(),
            expression_host=self.expression_host(),
            assembly_method=self.assembly_method(),
            cargo_mode=self.cargo_mode(),
        )
        if missing:
            blockers.append(
                "Assembly is blocked until the required module(s) are supplied: "
                + ", ".join(missing)
                + "."
            )
        return blockers

    # -- running -----------------------------------------------------------

    def read_settings(self) -> dict:
        context = {
            "design_mode": self.design_mode(),
            "purpose": self.purpose(),
            "propagation_host": self.propagation_host(),
            "expression_host": self.expression_host(),
            "assembly_method": self.assembly_method(),
            "require_mcs": self.mcs_required(),
            "require_linker": self.vector_type() == "Expression plasmid",
            "detected_modules": self.selected_modules(),
            "detected_module_count": len(self.selected_modules()),
            "source_manifest": source_manifest(self.source_documents(), self.source_names()),
        }
        if self.assembly_method() == "Gibson Assembly":
            context["overlap_length"] = self.overlap_spin.value()
        elif self.assembly_method() == "Golden Gate":
            context["type_iis_enzyme"] = str(self.type_iis_box.currentData())
        if self.design_mode() == "Guided default":
            components, _blockers, guided_context = self.guided_components()
            context.update(guided_context)
        else:
            manual, _blockers = self.manual_components()
            components = [*self.imported_components(), *manual]
        return {
            "backbone": self.normalized_backbone(),
            "components": components,
            "design_name": self.name_field.text().strip(),
            "host": self.expression_host(),
            "vector_type": self.vector_type(),
            "insertion_position": self.position_spin.value(),
            "topology": self.topology(),
            "design_context": context,
        }

    def running_text(self) -> str:
        return "Assembling and validating the design…"

    def run(self, document, settings):
        backbone = settings["backbone"]
        components = settings["components"]
        total = backbone.length + sum(len(item.sequence) for item in components)
        with guarded_operation("plasmid_design", total):
            return assemble_plasmid(
                backbone,
                design_name=settings["design_name"],
                host=settings["host"],
                vector_type=settings["vector_type"],
                insertion_position=int(settings["insertion_position"]),
                components=components,
                topology=settings["topology"],
                design_context=settings["design_context"],
            )

    # -- results -----------------------------------------------------------

    def show_results(self, design) -> None:
        self.metrics = MetricRow()
        self.add_result_widget(self.metrics)
        self.metrics.show_metrics(design_metrics(design))
        if design.has_errors:
            self.notice.fail(BLOCKED_BY_ERRORS)
        elif not design.issues:
            self.notice.inform(NO_ISSUES)

        self.issues_table = ResultTable(empty_text=NO_ISSUES)
        self.add_result_section("Deterministic validation", self.issues_table, shown=True)
        self.issues_table.show_rows(design_issue_rows(design))

        self.map_figure = SvgFigure()
        self.add_result_section("Design map", self.map_figure)
        self.map_figure.show_svg(
            map_svg(
                design.document,
                design.features,
                topology=design.document.topology,
                title=design.document.name,
            )
        )

        self.features_table = ResultTable(empty_text="This design carries no feature.")
        self.add_result_section("Design features", self.features_table)
        self.features_table.show_rows(
            [
                {
                    "Feature": str(feature.get("label") or feature.get("type") or ""),
                    "Type": str(feature.get("type") or ""),
                    "Start": feature.get("start"),
                    "End": feature.get("end"),
                    "Strand": feature.get("strand"),
                }
                for feature in design.features
            ]
        )

        self._build_handoffs(design)
        self._build_saves(design)
        self.method_box.setText(METHOD + self._reference_lines(design))

    def _build_handoffs(self, design) -> None:
        self.handoff_row = QWidget()
        row = QHBoxLayout(self.handoff_row)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        caption = QLabel("Open this design in")
        caption.setObjectName("muted")
        row.addWidget(caption)
        self.handoff_buttons: dict[str, QPushButton] = {}
        for label, route in HANDOFFS:
            button = plain_button(label)
            button.setEnabled(not design.has_errors)
            button.clicked.connect(lambda _checked=False, target=route: self._hand_off(target))
            row.addWidget(button)
            self.handoff_buttons[route] = button
        row.addStretch(1)
        self.add_result_widget(self.handoff_row)

    def _hand_off(self, route: str) -> None:
        if self.result is None or self.result.has_errors:
            return
        self.handoffRequested.emit(
            route,
            {
                "document": self.result.document,
                "label": f"{self.result.document.name} · design, not saved yet",
                "input_ids": self.input_ids(),
            },
        )

    def _build_saves(self, design) -> None:
        stem = safe_export_stem(design.document.name, fallback="CloneOne_vector_design")
        self.add_save_button(
            "Save annotated design as GenBank to library",
            lambda: ToolOutput(
                data=genbank_export(
                    design.document,
                    design.features,
                    name=design.document.name,
                    topology=design.document.topology,
                ).encode("utf-8"),
                file_name=f"{stem}_DRAFT.gb",
                mime="text/plain",
            ),
        )
        self.add_save_button(
            "Save design sequence as FASTA to library",
            lambda: ToolOutput(
                data=design_fasta(design).encode("utf-8"),
                file_name=f"{stem}_DRAFT.fasta",
                mime="text/plain",
            ),
        )
        self.add_save_button(
            "Save feature table as CSV to library",
            lambda: ToolOutput(
                data=feature_table_csv(design.features).encode("utf-8"),
                file_name=f"{stem}_features_DRAFT.csv",
                mime="text/csv",
            ),
        )
        self.add_save_button(
            "Save design audit as JSON to library",
            lambda: ToolOutput(
                data=design_json(design).encode("utf-8"),
                file_name=f"{stem}_audit_DRAFT.json",
                mime="application/json",
            ),
        )

    @staticmethod
    def _reference_lines(design) -> str:
        envelope = design.envelope
        parts = []
        if envelope.warnings:
            parts.append(
                "<br><br><b>Warnings</b>"
                + "".join(f"<br>&bull; {warning}" for warning in envelope.warnings)
            )
        if envelope.references:
            parts.append(
                "<br><br><b>References</b>"
                + "".join(
                    f"<br>&bull; <a href='{reference.url}'>"
                    f"{reference.citation or reference.title}</a>"
                    for reference in envelope.references
                )
            )
        return "".join(parts)


class ModuleChooser(QWidget):
    """Which detected modules to carry, with their name and orientation."""

    changed = Signal()

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._rows: list[tuple[str, QCheckBox, QLineEdit, QComboBox]] = []
        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(4)
        self.empty_label = QLabel(NO_MODULES)
        self.empty_label.setObjectName("muted")
        self.empty_label.setWordWrap(True)
        self._layout.addWidget(self.empty_label)

    def show_modules(self, modules) -> None:
        while self._layout.count() > 1:
            item = self._layout.takeAt(1)
            if item.widget() is not None:
                item.widget().deleteLater()
        self._rows = []
        self.empty_label.setVisible(not modules)
        for module in modules:
            holder = QWidget()
            row = QHBoxLayout(holder)
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(8)
            tick = QCheckBox(CARRY)
            tick.toggled.connect(lambda _on: self.changed.emit())
            name = QLineEdit(str(module["label"]))
            name.setMinimumWidth(190)
            name.setMaximumWidth(280)
            orientation = QComboBox()
            for label in ORIENTATION_LABELS:
                orientation.addItem(label, label)
            caption = QLabel(
                f"{module['source_name']} · {module['category']} · "
                f"{module['ui_start']}–{module['ui_end']} · {module['confidence']}"
            )
            caption.setObjectName("muted")
            row.addWidget(tick)
            row.addWidget(name)
            row.addWidget(orientation)
            row.addWidget(caption, 1)
            self._layout.addWidget(holder)
            self._rows.append((str(module["module_id"]), tick, name, orientation))

    def chosen(self) -> list[tuple[str, str, str]]:
        return [
            (module_id, name.text().strip(), str(orientation.currentData()))
            for module_id, tick, name, orientation in self._rows
            if tick.isChecked()
        ]

    def tick_for(self, module_id: str) -> QCheckBox:
        for candidate, tick, _name, _orientation in self._rows:
            if candidate == module_id:
                return tick
        raise KeyError(module_id)


class ManualComponentRow(QWidget):
    """One ordered component in Manual assembly."""

    changed = Signal()

    def __init__(self, number: int, parent: QWidget | None = None):
        super().__init__(parent)
        self.number = int(number)
        self.editor = ComponentEditor(
            label=f"Component {self.number}", category="user-defined", required=True
        )
        self.editor.changed.connect(self.changed.emit)
        self.category_box = QComboBox()
        for category in PART_CATEGORIES:
            self.category_box.addItem(category, category)
        self.category_box.currentIndexChanged.connect(lambda _index: self.changed.emit())
        self.orientation_box = QComboBox()
        for orientation in ("forward", "reverse"):
            self.orientation_box.addItem(orientation, orientation)
        choices = QHBoxLayout()
        choices.setContentsMargins(0, 0, 0, 0)
        choices.addWidget(QLabel("Category"))
        choices.addWidget(self.category_box, 1)
        choices.addWidget(QLabel("Placement"))
        choices.addWidget(self.orientation_box, 1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(3)
        layout.addWidget(self.editor)
        layout.addLayout(choices)

    def component(self, *, host: str):
        self.editor.category = str(self.category_box.currentData())
        return self.editor.component(host=host, orientation=str(self.orientation_box.currentData()))
