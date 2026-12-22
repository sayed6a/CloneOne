"""Lambda Red Recombineering: the fragment, the oligos, and the proof.

The design itself is ``cloneone.services.recombineering``. This screen asks
what to do to which part of the locus, and shows what comes back: the
linear fragment, the oligos that build and check it, what the sequence can
and cannot vouch for, and the two product sizes that tell a recombinant
from an unchanged chromosome.
"""

from __future__ import annotations

from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QWidget,
)

from cloneone.core.contracts import MoleculeType
from cloneone.desktop import host
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, ResultTable
from cloneone.services import recombineering as science_recombineering
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.recombineering import (
    ANNEAL_DEFAULT,
    ANNEAL_MAXIMUM,
    ANNEAL_MINIMUM,
    ARM_DEFAULT,
    ARM_MAXIMUM,
    ARM_MINIMUM,
    OPERATIONS,
    RECOGNITION_SITES,
    design_recombineering,
    fragment_fasta,
    oligo_csv,
    oligo_rows,
)

METHOD = (
    "<b>What is designed, and what it does not establish</b><br>"
    "&bull; The homology arms are cut from this record, either side of the region chosen. "
    f"λ-Red works with short homology, so they are designed between {ARM_MINIMUM} and "
    f"{ARM_MAXIMUM} bases (Murphy, <i>J Bacteriol</i> 180:2063, 1998; Datsenko &amp; Wanner, "
    "<i>PNAS</i> 97:6640–6645, 2000).<br>"
    "&bull; The two long primers carry an arm as a 5′ tail and anneal to the cassette, so "
    "one PCR gives the fragment. The verification primers sit outside both arms, which is "
    "what makes a product evidence that the chromosome changed rather than evidence that the "
    "cassette exists.<br>"
    "&bull; Melting temperatures are nearest-neighbour values for the part of each oligo "
    "that anneals, not for the tail.<br>"
    "&bull; CloneOne carries no marker, no plasmid and no strain. The cassette is yours, and "
    "what it contains is your statement, not CloneOne's.<br>"
    "&bull; An arm or a primer is counted against this record and nothing wider: CloneOne "
    "ships no genome and sends nothing anywhere. An arm unique in a 3 kb locus is not "
    "thereby unique in a chromosome — load the whole chromosome and the same checks cover "
    "all of it.<br>"
    "&bull; No recombination efficiency is reported. Nothing in a sequence predicts how "
    "often the event happens; that is settled by selection and by sequencing the junction."
)


class LambdaRedScreen(ToolScreen):
    route = "lambda-red"
    title = "Lambda Red Recombineering"
    description = (
        "Replace, delete or insert at a chromosomal locus: the linear fragment to make, the "
        "oligos that build and check it, and the product sizes that prove it worked."
    )
    run_label = "Design the recombineering"
    method_text = METHOD
    method_sources = (science_recombineering,)

    def __init__(self, store, item_id=None, parent=None):
        self.cassette_name = ""
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  What to do, and where")
        group.set_help(
            "Positions are 1-based and count along this record, both ends included. An "
            "insertion goes in before the base you name, and removes nothing."
        )
        self.operation_box = QComboBox()
        for operation in OPERATIONS:
            self.operation_box.addItem(operation, operation)
        self.operation_box.currentIndexChanged.connect(lambda _index: self._operation_changed())
        group.add_stacked("Operation", self.operation_box)
        # One row, not two: a spin box can live in only one layout, and an
        # insertion is the same row with its second half taken away.
        self.start_spin = QSpinBox()
        self.start_spin.setRange(1, 1)
        self.end_spin = QSpinBox()
        self.end_spin.setRange(1, 1)
        self.to_label = QLabel("to")
        region = QWidget()
        span = QHBoxLayout(region)
        span.setContentsMargins(0, 0, 0, 0)
        span.setSpacing(8)
        span.addWidget(self.start_spin)
        span.addWidget(self.to_label)
        span.addWidget(self.end_spin)
        span.addStretch(1)
        group.add_stacked("Target region", region)
        self.region_caption = group.label_for(region)
        self.region_note = QLabel("")
        self.region_note.setObjectName("muted")
        self.region_note.setWordWrap(True)
        group.add_widget(self.region_note)
        self.gene_spin = QSpinBox()
        self.gene_spin.setRange(0, 1)
        self.gene_spin.setSpecialValueText("not given")
        group.add_stacked("The gene's first base, for the reading frame (optional)", self.gene_spin)
        self.region_group = group

        cassette = self.add_settings_group("3  The cassette")
        cassette.set_help(
            "What goes in: a resistance cassette, a tag, a reporter. Paste it, or take it "
            "from the library. CloneOne supplies none of these — the sequence is yours, and "
            "it is used exactly as given."
        )
        self.cassette_box = QPlainTextEdit()
        self.cassette_box.setPlaceholderText("The cassette sequence, 5′→3′")
        self.cassette_box.setFixedHeight(72)
        self.cassette_box.textChanged.connect(self._cassette_changed)
        cassette.add_widget(self.cassette_box)
        picker = QWidget()
        line = QHBoxLayout(picker)
        line.setContentsMargins(0, 0, 0, 0)
        self.pick_button = QPushButton("Take the cassette from library…")
        self.pick_button.clicked.connect(self._choose_cassette)
        self.clear_button = QPushButton("Clear")
        self.clear_button.clicked.connect(self._clear_cassette)
        line.addWidget(self.pick_button)
        line.addWidget(self.clear_button)
        line.addStretch(1)
        cassette.add_widget(picker)
        self.cassette_note = QLabel("")
        self.cassette_note.setObjectName("muted")
        self.cassette_note.setWordWrap(True)
        cassette.add_widget(self.cassette_note)
        self.flank_box = QComboBox()
        for label in RECOGNITION_SITES:
            self.flank_box.addItem(label, label)
        cassette.add_stacked("Flank the cassette with a recognition site", self.flank_box)
        self.flank_note = QLabel(
            "A site on each side lets the cassette be excised later by its recombinase. "
            "CloneOne carries the site; it carries neither the recombinase nor the plasmid "
            "that supplies it."
        )
        self.flank_note.setObjectName("muted")
        self.flank_note.setWordWrap(True)
        cassette.add_widget(self.flank_note)
        self.cassette_group = cassette

        oligos = self.add_settings_group("4  Arms and oligos")
        oligos.set_help(
            "The arms decide where the fragment lands. Datsenko and Wanner worked with 36-50 "
            "bases, which is what a single ordered primer carries comfortably; longer arms "
            f"recombine better and cost more, so anything from {ARM_MINIMUM} to {ARM_MAXIMUM} "
            "is allowed here. The annealing length is the part of each long primer that sits "
            "on the cassette; the melting temperature is the one the verification primers are "
            "chosen to meet."
        )
        self.arm_spin = QSpinBox()
        self.arm_spin.setRange(ARM_MINIMUM, ARM_MAXIMUM)
        self.arm_spin.setValue(ARM_DEFAULT)
        self.arm_spin.setSuffix(" bases")
        oligos.add_stacked("Homology arm on each side", self.arm_spin)
        self.arm_note = QLabel(
            "50 bases on each side is the usual choice. Below 35 the method starts to fail; "
            "above about 60 the primer becomes expensive to synthesise cleanly."
        )
        self.arm_note.setObjectName("muted")
        self.arm_note.setWordWrap(True)
        oligos.add_widget(self.arm_note)
        self.anneal_spin = QSpinBox()
        self.anneal_spin.setRange(ANNEAL_MINIMUM, ANNEAL_MAXIMUM)
        self.anneal_spin.setValue(ANNEAL_DEFAULT)
        self.anneal_spin.setSuffix(" bases")
        self.anneal_row = oligos.add_stacked(
            "Of each long primer, the part that anneals to the cassette", self.anneal_spin
        )
        self.tm_spin = QDoubleSpinBox()
        self.tm_spin.setRange(45.0, 72.0)
        self.tm_spin.setDecimals(1)
        self.tm_spin.setValue(60.0)
        self.tm_spin.setSuffix(" °C")
        oligos.add_stacked("Melting temperature for the verification primers", self.tm_spin)
        self.oligo_group = oligos

        self._operation_changed()

    # -- the item ----------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is MoleculeType.PROTEIN:
            self.notice.fail("This designs a chromosomal edit. Choose a DNA record.")
            self.run_bar.set_ready(False, "")
            return
        length = len(document.sequence)
        self.start_spin.setRange(1, max(1, length))
        self.end_spin.setRange(1, max(1, length))
        self.gene_spin.setRange(0, max(1, length))
        # Something sensible to look at: a region in the middle of the record.
        self.start_spin.setValue(max(1, length // 3))
        self.end_spin.setValue(max(1, min(length, length // 3 + 299)))
        self.region_note.setText(
            f"This record is {length:,} bases. The arms are cut from it, so it must hold the "
            "target and enough sequence on both sides of it."
        )
        super().on_item_loaded(document)
        self._update_ready()

    def _operation_changed(self) -> None:
        """A deletion carries no cassette; an insertion has no end."""

        operation = str(self.operation_box.currentData())
        inserting = operation == "Insert at a point"
        deleting = operation == "Delete the target region"
        self.region_caption.setText("Insert before base" if inserting else "Target region")
        self.to_label.setVisible(not inserting)
        self.end_spin.setVisible(not inserting)
        self.cassette_group.setVisible(not deleting)
        self.oligo_group.set_row_visible(self.anneal_row, not deleting)
        self._update_ready()

    def _cassette_changed(self) -> None:
        text = "".join(self.cassette_box.toPlainText().split()).upper()
        if text and not self.cassette_name:
            self.cassette_note.setText(f"{len(text):,} bases, pasted here.")
        elif not text:
            self.cassette_note.setText("")
        self._update_ready()

    def _choose_cassette(self) -> None:
        from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            extensions=SEQUENCE_EXTENSIONS,
            title="Choose the cassette",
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
            self.cassette_name = record.name
            self.cassette_box.setPlainText(document.sequence)
            self.cassette_note.setText(
                f"{record.name}: {document.length:,} bases, taken from the library."
            )
            self._update_ready()

        dialog.finished.connect(chosen)
        dialog.open()

    def _clear_cassette(self) -> None:
        self.cassette_name = ""
        self.cassette_box.setPlainText("")
        self.cassette_note.setText("")
        self._update_ready()

    def _update_ready(self) -> None:
        if self.document is None:
            return
        operation = str(self.operation_box.currentData())
        cassette = "".join(self.cassette_box.toPlainText().split())
        if operation != "Delete the target region" and not cassette:
            self.run_bar.set_ready(False, "Supply the cassette this design is to put in.")
            return
        self.run_bar.set_ready(True, "")

    def read_settings(self) -> dict:
        operation = str(self.operation_box.currentData())
        inserting = operation == "Insert at a point"
        deleting = operation == "Delete the target region"
        return {
            "operation": operation,
            "start": int(self.start_spin.value()),
            "end": int(self.start_spin.value() if inserting else self.end_spin.value()),
            "cassette": "" if deleting else "".join(self.cassette_box.toPlainText().split()),
            "flank": RECOGNITION_SITES[str(self.flank_box.currentData())] if not deleting else "",
            "flank_name": str(self.flank_box.currentData()),
            "arm": int(self.arm_spin.value()),
            "anneal": int(self.anneal_spin.value()),
            "tm": float(self.tm_spin.value()),
            "gene_start": int(self.gene_spin.value()) or None,
            "cassette_name": self.cassette_name,
        }

    def running_text(self) -> str:
        return "Designing the fragment…"

    # -- running -----------------------------------------------------------

    def run(self, document, settings):
        if settings["end"] < settings["start"] and settings["operation"] != "Insert at a point":
            raise ValueError(
                "The target region ends before it begins. Put the smaller position first."
            )
        design = design_recombineering(
            document.sequence,
            start=settings["start"],
            end=settings["end"],
            cassette=settings["cassette"],
            operation=settings["operation"],
            arm_length=settings["arm"],
            anneal_length=settings["anneal"],
            flank=settings["flank"],
            target_tm=settings["tm"],
            gene_start=settings["gene_start"],
        )
        return {"design": design, "settings": settings, "name": document.name}

    def show_results(self, result) -> None:
        design = result["design"]
        settings = result["settings"]
        metrics = MetricRow()
        values = [
            ("Operation", design.operation.replace(" the target region", "")),
            ("Fragment", f"{design.fragment_length:,} bp"),
            ("Each arm", f"{len(design.left_arm)} bases"),
            ("Oligos to order", f"{len(design.oligos)}"),
        ]
        if design.cassette:
            values.append(("Cassette", f"{len(design.cassette):,} bp"))
        if settings["flank_name"] != "None" and design.cassette:
            values.append(("Flanked by", settings["flank_name"].split(" (")[0]))
        metrics.show_metrics(values)
        self.add_result_widget(metrics)

        warnings = [row for row in design.findings if row["Verdict"] == "Warning"]
        if warnings:
            self.notice.warn(
                f"{len(warnings)} thing{'s' if len(warnings) > 1 else ''} to look at before "
                "ordering: see the checks below."
            )

        oligos = ResultTable()
        oligos.fit_to_rows(min(6, max(2, len(design.oligos))))
        oligos.show_rows(oligo_rows(design))
        self.add_result_section("The oligos to order", oligos, shown=True)

        checks = ResultTable()
        checks.fit_to_rows(8)
        checks.show_rows(design.findings)
        self.add_result_section("What the sequence can vouch for", checks, shown=True)

        if design.products:
            products = ResultTable()
            products.fit_to_rows(2)
            products.show_rows(design.products)
            self.add_result_section("What the verification PCR should give", products, shown=True)

        view = QPlainTextEdit()
        view.setReadOnly(True)
        font = QFont(host.MONOSPACE_FONT)
        font.setStyleHint(QFont.StyleHint.Monospace)
        font.setPointSize(11)
        view.setFont(font)
        view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        view.setMinimumHeight(180)
        view.setPlainText(_fragment_view(design))
        self.add_result_section("The fragment to make", view, shown=True)

        stem = safe_export_stem(result["name"], fallback="locus")
        self.add_save_button(
            "Save the fragment as FASTA to library",
            lambda: ToolOutput(
                data=fragment_fasta(
                    design, f"{result['name']} {design.operation.lower()}"
                ).encode(),
                file_name=f"{stem}_recombineering_fragment.fasta",
                mime="text/plain",
            ),
        )
        self.add_save_button(
            "Save the oligos as CSV to library",
            lambda: ToolOutput(
                data=oligo_csv(design).encode(),
                file_name=f"{stem}_recombineering_oligos.csv",
                mime="text/csv",
            ),
        )


def _fragment_view(design, width: int = 60) -> str:
    """The fragment in blocks, with its parts named above them."""

    parts = [("left arm", len(design.left_arm))]
    payload = design.fragment_length - len(design.left_arm) - len(design.right_arm)
    if payload:
        parts.append(("cassette" if design.cassette else "join", payload))
    parts.append(("right arm", len(design.right_arm)))
    legend = " · ".join(f"{name} {size:,} bp" for name, size in parts)
    lines = [f"{legend}", ""]
    sequence = design.fragment
    for start in range(0, len(sequence), width):
        lines.append(f"{start + 1:>7}  {sequence[start : start + width]}")
    return "\n".join(lines)
