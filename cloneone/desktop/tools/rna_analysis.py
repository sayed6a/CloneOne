"""RNA Analysis: what an RNA is, what shape it takes, and what it binds.

Three services answer the three questions and this screen only asks them:
``rna_analysis`` for the class and subtype, ``sequence_composition`` for
what the molecule is made of, and ``rna_structure`` for the fold and
``nucleic_thermodynamics`` for a duplex with another strand.
"""

from __future__ import annotations

from PySide6.QtGui import QFont
from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QLabel, QPlainTextEdit

from cloneone.core.contracts import MoleculeType
from cloneone.desktop import host
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, ResultTable
from cloneone.services import nucleic_thermodynamics as science_nucleic_thermodynamics
from cloneone.services import rna_structure as science_rna_structure
from cloneone.services import sequence_composition as science_sequence_composition
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.nucleic_thermodynamics import duplex
from cloneone.services.rna_analysis import (
    RNA_SOURCE_TAXA,
    classify_rna_sequence,
    rna_analysis_csv,
    rna_source_domain,
)
from cloneone.services.rna_structure import MAX_LENGTH, fold
from cloneone.services.sequence_composition import composition, composition_rows

METHOD = (
    "<b>What is calculated, and what it rests on</b><br>"
    "&bull; The class and subtype are read from the record's own annotation where it has "
    "one, and otherwise from small, transparent motif and length checks. CloneOne carries no "
    "Rfam, no tRNA database and no reference transcripts: a call from a motif is not a call "
    "from a database, and the basis of every call is reported with it.<br>"
    "&bull; The structure is the one of least free energy under the Turner nearest-neighbour "
    "model, computed here by Zuker and Stiegler's method. It is a hypothesis about a "
    "molecule, not a measurement of one.<br>"
    "&bull; Binding to another strand is the nearest-neighbour model for a perfect duplex. A "
    "mismatched or bulged pairing is refused rather than approximated.<br>"
    "&bull; What this folding model does not do is written down in "
    "docs/SCIENTIFIC_LIMITS.md: coaxial stacking across a mismatch, and the measured table "
    "for 2×2 internal loops."
)


class RnaAnalysisScreen(ToolScreen):
    route = "rna-analysis"
    title = "RNA Analysis"
    description = (
        "What an RNA sequence is, what it is made of, the structure of least free energy, "
        "and what it would take to pull it away from another strand."
    )
    run_label = "Analyse this RNA"
    method_text = METHOD
    method_sources = (science_nucleic_thermodynamics, science_rna_structure, science_sequence_composition,)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Source and conditions")
        group.set_help(
            "The taxon decides which RNA classes are considered and which expression context "
            "is reported. The temperature is the one the structure is folded at."
        )
        self.taxon_box = QComboBox()
        for taxon in RNA_SOURCE_TAXA:
            self.taxon_box.addItem(taxon, taxon)
        group.add_stacked("RNA source taxon", self.taxon_box)
        self.temperature = QDoubleSpinBox()
        self.temperature.setRange(0.0, 100.0)
        self.temperature.setDecimals(1)
        self.temperature.setValue(37.0)
        self.temperature.setSuffix(" °C")
        group.add_stacked("Fold at", self.temperature)

        partner = self.add_settings_group("3  Binding partner (optional)")
        partner.set_help(
            "A second strand to pair this one with along its whole length: a guide and its "
            "target, a probe and its transcript. Leave it empty to analyse the RNA alone."
        )
        self.partner = QPlainTextEdit()
        self.partner.setPlaceholderText("The other strand, 5′→3′ — optional")
        self.partner.setFixedHeight(64)
        partner.add_widget(self.partner)
        self.partner_note = QLabel("")
        self.partner_note.setObjectName("muted")
        self.partner_note.setWordWrap(True)
        partner.add_widget(self.partner_note)

    # -- the item ----------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is MoleculeType.PROTEIN:
            self.notice.fail("This reads RNA or DNA. Choose a nucleotide record.")
            self.run_bar.set_ready(False, "")
            return
        if len(document.sequence) > MAX_LENGTH:
            self.notice.warn(
                f"{len(document.sequence):,} bases: the class and the composition are "
                f"reported, but folding stops at {MAX_LENGTH:,}."
            )
        super().on_item_loaded(document)

    def read_settings(self) -> dict:
        return {
            "taxon": str(self.taxon_box.currentData()),
            "temperature": float(self.temperature.value()),
            "partner": "".join(self.partner.toPlainText().split()).upper(),
        }

    def running_text(self) -> str:
        return "Reading the RNA…"

    # -- running -----------------------------------------------------------

    def run(self, document, settings):
        envelope = classify_rna_sequence(document, domain=rna_source_domain(settings["taxon"]))
        sequence = document.sequence
        result = {
            "classification": envelope.results["classification"],
            "context": envelope.results.get("expression_context") or {},
            "composition": composition(sequence),
            "rows": composition_rows(sequence, rna=True),
            "document": document,
            "envelope": envelope,
            "structure": None,
            "structure_refused": "",
            "duplex": None,
            "duplex_refused": "",
            "temperature": settings["temperature"],
        }
        try:
            result["structure"] = fold(
                sequence, temperature_c=settings["temperature"], molecule="rna"
            )
        except ValueError as exc:
            result["structure_refused"] = str(exc)
        if settings["partner"]:
            try:
                result["duplex"] = duplex(
                    sequence,
                    settings["partner"],
                    molecule="rna",
                    temperature_c=settings["temperature"],
                )
            except ValueError as exc:
                result["duplex_refused"] = str(exc)
        return result

    def show_results(self, result) -> None:
        call = result["classification"]
        found = result["composition"]
        structure = result["structure"]
        metrics = MetricRow()
        values = [
            ("RNA class", str(call.get("rna_class", "—"))),
            ("Subtype", str(call.get("subtype", "—"))),
            ("Confidence", str(call.get("confidence", "—"))),
            ("Length", f"{found.length:,} nt"),
            ("GC", f"{found.gc_percent:.1f}%"),
        ]
        if structure is not None:
            values.append(("Folded ΔG", f"{structure.free_energy:.2f} kcal/mol"))
        metrics.show_metrics(values)
        self.add_result_widget(metrics)

        basis = QLabel(f"What that call rests on: {call.get('basis', '—')}")
        basis.setObjectName("muted")
        basis.setWordWrap(True)
        self.add_result_widget(basis)

        table = ResultTable()
        table.fit_to_rows(6)
        table.show_rows(result["rows"])
        self.add_result_section("Base composition", table, shown=True)

        if structure is not None:
            view = QPlainTextEdit()
            view.setReadOnly(True)
            font = QFont(host.MONOSPACE_FONT)
            font.setStyleHint(QFont.StyleHint.Monospace)
            font.setPointSize(11)
            view.setFont(font)
            view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
            view.setMinimumHeight(160)
            view.setPlainText(_blocks(structure.sequence, structure.dot_bracket))
            self.add_result_section("Structure of least free energy", view, shown=True)
            summary = QLabel(
                f"{structure.free_energy:.2f} kcal/mol at {result['temperature']:g} °C · "
                f"{len(structure.pairs)} base pairs in {structure.stems} "
                f"{'stem' if structure.stems == 1 else 'stems'}. A predicted structure is a "
                "hypothesis about the molecule, not a measurement of it."
            )
            summary.setObjectName("muted")
            summary.setWordWrap(True)
            self.add_result_widget(summary)
        elif result["structure_refused"]:
            refused = QLabel(f"Not folded: {result['structure_refused']}")
            refused.setObjectName("muted")
            refused.setWordWrap(True)
            self.add_result_widget(refused)

        pairing = result["duplex"]
        if pairing is not None:
            duplex_table = ResultTable()
            duplex_table.fit_to_rows(4)
            duplex_table.show_rows(
                [
                    {"Quantity": "ΔG", "Value": f"{pairing.free_energy:.2f} kcal/mol"},
                    {"Quantity": "ΔH", "Value": f"{pairing.enthalpy:.2f} kcal/mol"},
                    {"Quantity": "ΔS", "Value": f"{pairing.entropy:.2f} cal/(mol·K)"},
                    {"Quantity": "Melting temperature", "Value": f"{pairing.melting_c:.2f} °C"},
                ]
            )
            self.add_result_section("Binding to the other strand", duplex_table, shown=True)
        elif result["duplex_refused"]:
            self.partner_note.setText(f"Not paired: {result['duplex_refused']}")

        stem = safe_export_stem(result["document"].name, fallback="rna")
        self.add_save_button(
            "Save the analysis as CSV to library",
            lambda: ToolOutput(
                data=rna_analysis_csv(result["document"], result["envelope"]).encode("utf-8"),
                file_name=f"{stem}_rna_analysis.csv",
                mime="text/csv",
            ),
        )
        if structure is not None:
            self.add_save_button(
                "Save the structure as text to library",
                lambda: ToolOutput(
                    data=(
                        f">{result['document'].name} · {structure.free_energy:.2f} kcal/mol at "
                        f"{result['temperature']:g} °C\n{structure.sequence}\n"
                        f"{structure.dot_bracket}\n"
                    ).encode(),
                    file_name=f"{stem}_structure.txt",
                    mime="text/plain",
                ),
            )


def _blocks(sequence: str, dot_bracket: str, width: int = 60) -> str:
    """The sequence over its structure, in blocks with positions."""

    lines = []
    for start in range(0, len(sequence), width):
        lines.append(f"{start + 1:>6}  {sequence[start : start + width]}")
        lines.append(f"{'':>6}  {dot_bracket[start : start + width]}")
        lines.append("")
    return "\n".join(lines).rstrip()
