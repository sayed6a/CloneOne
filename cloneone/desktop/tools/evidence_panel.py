"""Importing another program's result as evidence, natively.

Every format is parsed by ``cloneone.services.scientific_evidence``; this panel
only collects the file and the facts the parsers insist on (the exact sequence
id, the program version, the database release, the original FASTA).
"""

from __future__ import annotations

import io
import json

from Bio import SeqIO
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS
from cloneone.desktop.tools.widgets import FormGroup, NoticeBar
from cloneone.services.scientific_evidence import (
    evidence_template,
    hmmer_domtblout,
    infernal_tblout,
    interproscan_tsv,
    load_evidence,
    signalp_summary,
    trnascan_table,
)

JSON_FORMAT = "CloneOne evidence JSON"
PROTEIN_FORMATS = (
    JSON_FORMAT,
    "SignalP 6 summary",
    "InterProScan 5 TSV",
    "HMMER 3 hmmscan domtblout",
    "HMMER 3 hmmsearch domtblout",
)
DNA_FORMATS = (
    JSON_FORMAT,
    "Infernal cmscan tblout",
    "Infernal cmsearch tblout",
    "tRNAscan-SE table",
)
EVIDENCE_EXTENSIONS = (".json", ".txt", ".tsv", ".tblout", ".domtblout", ".out")
EXPLANATION = (
    "Import a sequence-bound result using the template. Method, version, database release and "
    "exact sequence identity are checked. No sequence is sent to an external service."
)


def formats_for(molecule: str) -> tuple[str, ...]:
    if molecule == "protein":
        return PROTEIN_FORMATS
    if molecule == "DNA":
        return DNA_FORMATS
    return (JSON_FORMAT,)


class EvidencePanel(QWidget):
    """Collect one evidence package for a sequence, or say why it was refused."""

    evidenceChanged = Signal()
    fileRequested = Signal(str)  # "evidence" or "original"

    def __init__(self, molecule: str = "protein", parent: QWidget | None = None):
        super().__init__(parent)
        self.molecule = molecule
        self.package: dict | None = None
        self._evidence_bytes = b""
        self._original_bytes = b""

        form = QFormLayout(self)
        form.setContentsMargins(0, 0, 0, 0)
        form.setHorizontalSpacing(16)
        form.setVerticalSpacing(8)

        self.format_box = QComboBox()
        self.format_box.setMaximumWidth(FormGroup.CHOICE_WIDTH)
        self.format_box.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.format_box.addItems(formats_for(molecule))
        self.format_box.currentIndexChanged.connect(self._on_format_changed)
        form.addRow(QLabel("Evidence format"), self.format_box)

        self.evidence_label = QLabel("No file chosen.")
        self.evidence_button = QPushButton("Choose result file from library…")
        self.evidence_button.clicked.connect(lambda: self.fileRequested.emit("evidence"))
        # The file and the button that chooses it sit under their own name
        # at the left, rather than at opposite ends of the page.
        form.addRow(self._named("Model output", self.evidence_label, self.evidence_button))

        self.sequence_id = QLineEdit()
        self.version = QLineEdit()
        self.database_release = QLineEdit()
        self.organism_mode = QComboBox()
        self.organism_mode.addItems(["other", "eukarya"])
        self.taxonomic_mode = QComboBox()
        self.taxonomic_mode.addItems(
            ["bacterial", "archaeal", "eukaryotic", "mitochondrial", "general"]
        )
        self.database_name = QLineEdit("Pfam")
        self.independent_evalue = QDoubleSpinBox()
        self.independent_evalue.setDecimals(20)
        self.independent_evalue.setRange(1e-20, 1.0)
        self.independent_evalue.setValue(1e-5)
        self.family_classes = QPlainTextEdit("{}")
        self.family_classes.setFixedHeight(60)
        self.original_label = QLabel("No file chosen.")
        self.original_button = QPushButton("Choose original FASTA from library…")
        self.original_button.clicked.connect(lambda: self.fileRequested.emit("original"))

        self._rows: dict[str, tuple[QLabel, QWidget]] = {}
        for key, label, field in (
            ("sequence_id", "Sequence ID used in model output", self.sequence_id),
            ("version", "Actual model / program version", self.version),
            ("database_release", "Actual database / model release", self.database_release),
            ("organism_mode", "SignalP organism mode", self.organism_mode),
            ("taxonomic_mode", "tRNAscan-SE mode", self.taxonomic_mode),
            ("database_name", "HMM database name", self.database_name),
            (
                "independent_evalue",
                "Independent domain E-value review threshold",
                self.independent_evalue,
            ),
            (
                "family_classes",
                "Verified Rfam accession-to-class mapping (JSON)",
                self.family_classes,
            ),
            (
                "original",
                "Original FASTA used for this model run",
                self._row(self.original_label, self.original_button),
            ),
        ):
            caption = QLabel(label)
            caption.setWordWrap(True)
            form.addRow(caption, field)
            self._rows[key] = (caption, field)

        self.import_button = QPushButton("Import evidence")
        self.import_button.clicked.connect(self.import_evidence)
        self.import_button.setEnabled(False)
        form.addRow(self.import_button)
        self.notice = NoticeBar()
        form.addRow(self.notice)
        self._on_format_changed()

    @staticmethod
    def _named(label: str, *fields: QWidget) -> QWidget:
        """The name over the controls it names, both at the left margin."""

        holder = QWidget()
        stack = QVBoxLayout(holder)
        stack.setContentsMargins(0, 0, 0, 0)
        stack.setSpacing(3)
        caption = QLabel(label)
        caption.setStyleSheet("border: 0; font-size: 12px;")
        stack.addWidget(caption)
        line = QHBoxLayout()
        line.setContentsMargins(0, 0, 0, 0)
        line.setSpacing(8)
        for field in fields:
            line.addWidget(field)
        line.addStretch(1)
        stack.addLayout(line)
        return holder

    @staticmethod
    def _row(label: QLabel, button: QPushButton) -> QWidget:
        holder = QWidget()
        layout = QHBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(label, 1)
        layout.addWidget(button)
        return holder

    # -- the form ----------------------------------------------------------

    def selected_format(self) -> str:
        return self.format_box.currentText()

    def _visible_rows(self) -> set[str]:
        chosen = self.selected_format()
        if chosen == JSON_FORMAT:
            return set()
        rows = {"sequence_id", "version"}
        if chosen != "SignalP 6 summary":
            rows.add("database_release")
        if chosen == "SignalP 6 summary":
            rows.add("organism_mode")
        elif chosen == "tRNAscan-SE table":
            rows.add("taxonomic_mode")
        elif chosen.startswith("HMMER"):
            rows |= {"database_name", "independent_evalue"}
        elif chosen.startswith("Infernal"):
            rows.add("family_classes")
        if chosen != "InterProScan 5 TSV":
            rows.add("original")
        return rows

    def _on_format_changed(self) -> None:
        wanted = self._visible_rows()
        for key, (caption, field) in self._rows.items():
            caption.setVisible(key in wanted)
            field.setVisible(key in wanted)
        self.package = None
        self.notice.clear()
        self.evidenceChanged.emit()

    def template_text(self, sequence: str) -> str:
        """The import template for this sequence, to save or copy."""
        default = "SignalP" if self.molecule == "protein" else "Infernal"
        return json.dumps(evidence_template(sequence, self.molecule, default), indent=2)

    def set_file(self, which: str, name: str, data: bytes) -> None:
        if which == "original":
            self._original_bytes = data
            self.original_label.setText(name)
        else:
            self._evidence_bytes = data
            self.evidence_label.setText(name)
        self.import_button.setEnabled(bool(self._evidence_bytes))
        self.package = None
        self.notice.clear()
        self.evidenceChanged.emit()

    def wanted_extensions(self, which: str) -> tuple[str, ...]:
        if which == "original":
            return SEQUENCE_EXTENSIONS
        return (".json",) if self.selected_format() == JSON_FORMAT else EVIDENCE_EXTENSIONS

    # -- importing ---------------------------------------------------------

    def import_evidence(self) -> None:
        try:
            self.package = self._build_package()
        except (ValueError, TypeError, KeyError, UnicodeError, AttributeError) as exc:
            self.package = None
            self.notice.fail(str(exc))
        else:
            hits = len(self.package.get("hits", []))
            self.notice.inform(
                f"Imported {self.package.get('method', 'evidence')} "
                f"{self.package.get('method_version', '')}: {hits} region(s)."
            )
        self.evidenceChanged.emit()

    def _build_package(self) -> dict:
        if not self._evidence_bytes:
            raise ValueError("Choose the model result file first.")
        if not self.sequence:
            raise ValueError("Load a sequence before importing evidence for it.")
        chosen = self.selected_format()
        if chosen == JSON_FORMAT:
            return load_evidence(self._evidence_bytes, self.sequence, self.molecule)

        params: dict = {
            "sequence_id": self.sequence_id.text().strip(),
            "version": self.version.text().strip(),
        }
        if "database_release" in self._visible_rows():
            params["database_release"] = self.database_release.text().strip()
        if (
            not params["sequence_id"]
            or not params["version"]
            or ("database_release" in params and not params["database_release"])
        ):
            raise ValueError(
                "Provide the exact sequence ID, program version and applicable database release."
            )
        text = self._evidence_bytes.decode("utf-8-sig")
        run_sequence = ""
        if chosen != "InterProScan 5 TSV":
            records = list(
                SeqIO.parse(io.StringIO(self._original_bytes.decode("utf-8-sig")), "fasta")
            )
            matches = [record for record in records if record.id == params["sequence_id"]]
            if len(matches) != 1 or str(matches[0].seq).upper() != self.sequence:
                raise ValueError(
                    "Original model-input FASTA must contain one matching ID with this exact "
                    "sequence."
                )
            run_sequence = str(matches[0].seq).upper()

        if chosen == "InterProScan 5 TSV":
            return interproscan_tsv(text, self.sequence, **params)
        if chosen == "SignalP 6 summary":
            return signalp_summary(
                text,
                self.sequence,
                run_sequence=run_sequence,
                organism_mode=self.organism_mode.currentText(),
                **params,
            )
        if chosen == "tRNAscan-SE table":
            return trnascan_table(
                text, self.sequence, taxonomic_mode=self.taxonomic_mode.currentText(), **params
            )
        if chosen.startswith("HMMER"):
            return hmmer_domtblout(
                text,
                self.sequence,
                run_sequence=run_sequence,
                program="hmmscan" if "hmmscan" in chosen else "hmmsearch",
                database_name=self.database_name.text().strip(),
                independent_evalue=float(self.independent_evalue.value()),
                **params,
            )
        mapping = json.loads(self.family_classes.toPlainText() or "{}")
        if not isinstance(mapping, dict):
            # The web page raises ValueError with these words; keep both the same.
            raise ValueError("Rfam class mapping must be a JSON object.")  # noqa: TRY004
        return infernal_tblout(
            text,
            self.sequence,
            family_classes=mapping,
            program="cmscan" if "cmscan" in chosen else "cmsearch",
            **params,
        )

    sequence: str = ""

    def set_sequence(self, sequence: str) -> None:
        self.sequence = str(sequence or "")
        self.package = None
        self.notice.clear()

    def packages(self) -> list[dict]:
        return [self.package] if self.package else []
