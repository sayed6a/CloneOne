"""Prokaryotic Expression Analysis: a protein, a bacterium, and what to expect.

The bacterial counterpart of Protein Targeting & Secretion Analysis. Where
Protein Sequence Analysis reports a summary for whichever host is chosen,
this goes into the bacterial detail: which compartment the sequence points
to and on what evidence, how the three bacterial contexts compare, whether
the protein is likely to stay soluble or fall into inclusion bodies, and —
where the coding DNA and its 5′ context are to hand — whether the ribosome
has somewhere to bind and what the codons will cost.

Every number comes from a service that names its own method:
``expression_host_analysis`` and ``protein_profiling`` for localisation and
the host comparison, ``protein_solubility`` and ``protein_aggregation`` for
solubility, ``frame_integrity`` for the Shine-Dalgarno check, and
``protein_dna_design`` for the coding sequence.
"""

from __future__ import annotations

from PySide6.QtWidgets import QComboBox, QLabel, QPlainTextEdit, QSpinBox

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import MetricRow, ResultTable, SequenceBox
from cloneone.security import guarded_operation
from cloneone.services import expression_host_analysis as science_expression_host_analysis
from cloneone.services import frame_integrity as science_frame_integrity
from cloneone.services import protein_aggregation as science_protein_aggregation
from cloneone.services import protein_solubility as science_protein_solubility
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.expression_host_analysis import EXPRESSION_GOALS, analyze_expression_hosts
from cloneone.services.expression_hosts import host_choices
from cloneone.services.frame_integrity import SPACING_MAX, SPACING_MIN
from cloneone.services.protein_aggregation import aggrescan
from cloneone.services.protein_solubility import solubility_weighted_index, wilkinson_harrison

METHOD = (
    "<b>What is screened, and what it does not establish</b><br>"
    "&bull; Localisation candidates come from a sequence screen — hydrophobic segments, an "
    "N-terminal signal candidate, terminal motifs — not from a trained predictor. Absence of "
    "a feature in this screen is not proof of a cytosolic protein.<br>"
    "&bull; The host comparison is a rules table over the three bacterial contexts. It "
    "configures expectations; it does not predict yield.<br>"
    "&bull; Solubility is reported by two published rules that disagree often: the "
    "Wilkinson-Harrison canonical variable (1991, with the 1999 discriminant) and the "
    "Solubility-Weighted Index. Both are reported, and where they disagree that is the "
    "finding.<br>"
    "&bull; Aggregation propensity is AGGRESCAN's a3v/a4v windows. A hot spot is a sequence "
    "liability, not an observed inclusion body.<br>"
    f"&bull; The Shine-Dalgarno check asks whether a core sits {SPACING_MIN}-"
    f"{SPACING_MAX} nt ahead of the start codon. It reports the spacing; it does not "
    "redesign the 5′ end."
)


class ProkaryoticExpressionScreen(ToolScreen):
    route = "prokaryotic-expression-analysis"
    title = "Prokaryotic Expression Analysis"
    description = (
        "For a protein and a bacterial host: where it is likely to end up, how the bacterial "
        "contexts compare, whether it will stay soluble, and whether its coding sequence and "
        "5′ end suit the ribosome."
    )
    run_label = "Analyse expression in this host"
    method_text = METHOD
    method_sources = (science_frame_integrity, science_protein_solubility, science_protein_aggregation, science_expression_host_analysis,)

    def __init__(self, store, item_id=None, parent=None):
        self.protein = ""
        self.coding_dna = ""
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        group = self.add_settings_group("2  Protein")
        group.set_help(
            "A protein record is read as it stands. A nucleotide record is translated with "
            "the genetic code chosen here, and the coding sequence is kept for the codon and "
            "ribosome-binding checks below."
        )
        self.code_box = QSpinBox()
        self.code_box.setRange(1, 33)
        self.code_box.setValue(11)  # the bacterial table
        self.code_box.valueChanged.connect(lambda _value: self._read_protein())
        self.code_row = group.add_stacked(
            "NCBI genetic code for a nucleotide record", self.code_box
        )
        self.protein_box = SequenceBox(block=10, per_line=60)
        group.add_widget(self.protein_box)
        self.protein_note = QLabel("")
        self.protein_note.setObjectName("muted")
        self.protein_note.setWordWrap(True)
        group.add_widget(self.protein_note)

        host_group = self.add_settings_group("3  Host and objective")
        host_group.set_help(
            "The host sets the rules the comparison applies. The objective says what the "
            "protein is wanted for, which decides how each bacterial context is rated."
        )
        self.host_box = QComboBox()
        for host in host_choices("prokaryotic"):
            self.host_box.addItem(host, host)
        host_group.add_stacked("Bacterial expression host", self.host_box)
        self.goal_box = QComboBox()
        for goal in EXPRESSION_GOALS:
            self.goal_box.addItem(goal, goal)
        host_group.add_stacked("What the protein is wanted for", self.goal_box)

        translation = self.add_settings_group("4  The 5′ end, for the ribosome (optional)")
        translation.set_help(
            "The transcribed bases before the start codon. Given them, CloneOne looks for a "
            "Shine-Dalgarno core and reports how far it sits from the start."
        )
        self.upstream = QPlainTextEdit()
        self.upstream.setPlaceholderText("5′ UTR before the start codon, optional")
        self.upstream.setFixedHeight(56)
        translation.add_widget(self.upstream)

    # -- the item ----------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        self._read_protein()
        if not self.protein:
            self.run_bar.set_ready(False, "")
            return
        super().on_item_loaded(document)

    def _read_protein(self) -> None:
        """A protein record as it stands; a nucleotide record translated."""

        document = self.document
        self.protein = ""
        self.coding_dna = ""
        if document is None:
            return
        if document.molecule_type is MoleculeType.PROTEIN:
            self.protein = document.sequence
            self.protein_note.setText(
                f"{len(self.protein):,} residues, read as supplied. Without the coding DNA, "
                "the codon and ribosome-binding checks are not run."
            )
        else:
            self.coding_dna = document.sequence
            try:
                from Bio.Seq import Seq

                usable = document.sequence[: len(document.sequence) // 3 * 3]
                translated = Seq(usable).translate(table=self.code_box.value())
            except (ValueError, KeyError) as exc:
                self.notice.fail(str(exc))
                self.protein_box.set_sequence("")
                return
            self.protein = str(translated).rstrip("*")
            self.protein_note.setText(
                f"Translated from {len(document.sequence):,} nt with code "
                f"{self.code_box.value()}; the coding sequence is kept for the codon and "
                "ribosome-binding checks."
            )
        self.code_row.setVisible(document.molecule_type is not MoleculeType.PROTEIN)
        if "*" in self.protein:
            self.notice.warn(
                "The translation holds an internal stop. The screens below read the sequence "
                "as given; choose the right genetic code or an uninterrupted product."
            )
        self.protein_box.set_sequence(self.protein)
        self.run_bar.set_ready(bool(self.protein), "")

    def read_settings(self) -> dict:
        return {
            "protein": self.protein,
            "dna": self.coding_dna,
            "host": str(self.host_box.currentData()),
            "goal": str(self.goal_box.currentData()),
            "code": int(self.code_box.value()),
            "upstream": "".join(self.upstream.toPlainText().split()).upper(),
        }

    def running_text(self) -> str:
        return "Screening the sequence…"

    # -- running -----------------------------------------------------------

    def run(self, document, settings):
        protein = settings["protein"]
        if not protein:
            raise ValueError("There is no protein to analyse.")
        # The same guarded budget Protein Sequence Analysis runs under.
        with guarded_operation("protein_expression", len(protein)):
            hosts = analyze_expression_hosts(
                protein,
                domain="prokaryotic",
                origin="Bacterial",
                host=settings["host"],
                goal=settings["goal"],
            )
            solubility = {
                "index": solubility_weighted_index(protein),
                "rule": wilkinson_harrison(protein),
            }
            aggregation = aggrescan(protein)
        bacterial = [
            row
            for row in hosts["host_comparison"]
            if str(row.get("Host", "")).startswith(("E. coli", "Bacillus"))
        ]
        coding = self._coding_checks(settings)
        return {
            "hosts": hosts,
            "bacterial": bacterial,
            "solubility": solubility,
            "aggregation": aggregation,
            "coding": coding,
            "settings": settings,
            "name": document.name,
        }

    @staticmethod
    def _coding_checks(settings) -> dict:
        """The codon and ribosome-binding screens, where the DNA is to hand."""

        from cloneone.services.frame_integrity import ribosome_binding_site
        from cloneone.services.protein_dna_design import analyze_coding_dna

        dna, upstream = settings["dna"], settings["upstream"]
        found: dict = {"status": "not_run", "findings": [], "binding": None}
        if not dna:
            found["reason"] = (
                "No coding DNA: this record holds a protein. Load the gene to screen its "
                "codons and its 5′ end."
            )
            return found
        try:
            analysis = analyze_coding_dna(
                settings["protein"],
                dna,
                genetic_code=settings["code"],
                domain="prokaryotic",
                upstream_5=upstream,
            )
        except (ValueError, KeyError) as exc:
            found["reason"] = str(exc)
            return found
        found["status"] = analysis.get("status", "completed")
        found["findings"] = analysis.get("findings", [])
        found["gc_percent"] = analysis.get("gc_percent")
        found["translation_match"] = analysis.get("translation_match")
        if upstream:
            whole = upstream + dna
            site = ribosome_binding_site(whole, (), before=len(upstream))
            if site is None:
                found["binding"] = {
                    "found": False,
                    "note": (
                        "No Shine-Dalgarno core was found in the bases before the start "
                        "codon. A bacterial ribosome may not initiate here."
                    ),
                }
            else:
                start, end, label = site
                found["binding"] = {
                    "found": True,
                    "label": label,
                    "spacing": len(upstream) - end,
                    "sequence": whole[start:end],
                }
        return found

    # -- results -----------------------------------------------------------

    def show_results(self, result) -> None:
        hosts = result["hosts"]
        settings = result["settings"]
        solubility = result["solubility"]
        aggregation = result["aggregation"]
        localisation = hosts.get("localization_candidates") or []
        metrics = MetricRow()
        metrics.show_metrics(
            [
                ("Host", settings["host"]),
                ("Rating", str(hosts["host_assessment"].get("rating", "—"))),
                (
                    "Where it points",
                    str(localisation[0]["Candidate"]) if localisation else "—",
                ),
                ("Solubility rule", solubility["rule"].prediction),
                ("Solubility index", f"{solubility['index'].probability:.2f}"),
                ("Aggregation hot spots", f"{len(aggregation.hot_spots)}"),
            ]
        )
        self.add_result_widget(metrics)

        where = ResultTable()
        where.fit_to_rows(6)
        where.show_rows(localisation)
        self.add_result_section(
            "Where the sequence points, and on what evidence", where, shown=True
        )

        comparison = ResultTable()
        comparison.fit_to_rows(4)
        comparison.show_rows(
            [
                {
                    "Context": row.get("Host"),
                    "Compartment": row.get("Compartment"),
                    "Assessment": row.get("Assessment"),
                    "Supporting reasons": row.get("Supporting reasons"),
                    "Constraints": row.get("Constraints"),
                }
                for row in result["bacterial"]
            ]
        )
        self.add_result_section("The bacterial contexts compared", comparison, shown=True)

        liabilities = ResultTable(empty_text="No sequence liability was flagged by this screen.")
        liabilities.fit_to_rows(6)
        liabilities.show_rows(
            [
                {
                    "Feature": row.get("feature"),
                    "Level": row.get("level"),
                    "Reason": row.get("reason"),
                }
                for row in hosts.get("liabilities") or []
            ]
        )
        self.add_result_section("Sequence liabilities", liabilities, shown=True)

        rule = solubility["rule"]
        index = solubility["index"]
        soluble = ResultTable()
        soluble.fit_to_rows(5)
        soluble.show_rows(
            [
                {
                    "Measure": "Wilkinson–Harrison canonical variable",
                    "Value": f"{rule.canonical_variable:.3f} against {rule.discriminant:.2f}",
                    "Reading": rule.prediction,
                },
                {
                    "Measure": "Solubility-Weighted Index",
                    "Value": f"{index.index:.3f}",
                    "Reading": f"{index.probability:.0%} of such sequences are soluble",
                },
                {
                    "Measure": "AGGRESCAN hot spots",
                    "Value": f"{len(aggregation.hot_spots)}",
                    "Reading": (
                        "; ".join(
                            f"{spot.start + 1}–{spot.end} {spot.sequence[:12]}"
                            for spot in aggregation.hot_spots[:3]
                        )
                        or "none above the threshold"
                    ),
                },
            ]
        )
        self.add_result_section("Will it stay soluble?", soluble, shown=True)
        if (rule.prediction.startswith("Predicted insoluble")) != (index.probability < 0.5):
            disagreement = QLabel(
                "The two solubility rules disagree about this sequence. Neither is a "
                "measurement: treat the disagreement as the finding and plan a small "
                "expression test."
            )
            disagreement.setObjectName("muted")
            disagreement.setWordWrap(True)
            self.add_result_widget(disagreement)

        coding = result["coding"]
        binding = coding.get("binding")
        if binding is not None:
            text = (
                f"{binding['label']} at {binding['spacing']} nt before the start codon "
                f"({binding['sequence']}). "
                + (
                    "That is inside the usual window."
                    if SPACING_MIN <= binding["spacing"] <= SPACING_MAX
                    else f"The usual window is {SPACING_MIN}–{SPACING_MAX} nt."
                )
                if binding["found"]
                else binding["note"]
            )
            note = QLabel(text)
            note.setWordWrap(True)
            self.add_result_widget(note)
        if coding["status"] != "not_run":
            codons = ResultTable(empty_text="No codon-level liability was flagged.")
            codons.fit_to_rows(8)
            codons.show_rows(coding["findings"])
            self.add_result_section("The coding sequence", codons, shown=True)
        else:
            reason = QLabel(coding.get("reason", ""))
            reason.setObjectName("muted")
            reason.setWordWrap(True)
            self.add_result_widget(reason)

        stem = safe_export_stem(result["name"], fallback="expression")
        self.add_save_button(
            "Save this analysis as CSV to library",
            lambda: ToolOutput(
                data=_csv(result).encode(),
                file_name=f"{stem}_prokaryotic_expression.csv",
                mime="text/csv",
            ),
        )


def _csv(result) -> str:
    """The findings as a table, each under the screen that produced it."""

    import csv
    import io

    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(["Screen", "Item", "Value", "Note"])
    settings = result["settings"]
    hosts = result["hosts"]
    writer.writerow(["Host", settings["host"], hosts["host_assessment"].get("rating", ""), ""])
    writer.writerow(["Objective", settings["goal"], "", ""])
    for row in hosts.get("localization_candidates") or []:
        writer.writerow(
            ["Localisation", row.get("Candidate"), row.get("Evidence"), row.get("Reason")]
        )
    for row in result["bacterial"]:
        writer.writerow(["Context", row.get("Host"), row.get("Assessment"), row.get("Constraints")])
    for row in hosts.get("liabilities") or []:
        writer.writerow(["Liability", row.get("feature"), row.get("level"), row.get("reason")])
    rule = result["solubility"]["rule"]
    index = result["solubility"]["index"]
    writer.writerow(
        ["Solubility", "Wilkinson–Harrison", rule.prediction, f"{rule.canonical_variable:.3f}"]
    )
    writer.writerow(
        [
            "Solubility",
            "Solubility-Weighted Index",
            f"{index.index:.3f}",
            f"{index.probability:.3f}",
        ]
    )
    for spot in result["aggregation"].hot_spots:
        writer.writerow(
            ["Aggregation", f"{spot.start + 1}–{spot.end}", spot.sequence, "AGGRESCAN hot spot"]
        )
    binding = (result["coding"] or {}).get("binding")
    if binding and binding.get("found"):
        writer.writerow(
            ["Ribosome binding", binding["label"], binding["sequence"], f"{binding['spacing']} nt"]
        )
    for row in (result["coding"] or {}).get("findings") or []:
        writer.writerow(
            [
                "Coding sequence",
                row.get("Feature"),
                row.get("Sequence", ""),
                row.get("Interpretation", ""),
            ]
        )
    return buffer.getvalue()
