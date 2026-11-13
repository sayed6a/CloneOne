"""CDS Expression Cloning as a native screen.

The gene arrives ready: either an item from the library or the sequence GOI
Optimization hands over. From there the screen is the cloning workflow — join
the gene to a vector, check the junction's reading frame, read the digested and
ligated sequences, draw the construct's map, design its primers, and optionally
prepare an AI review request. Validation comes last, where the finished
construct can be read base by base against its translation.

Designing and codon-optimizing the gene is GOI Optimization's work, in the
Sequence group, so that it does not sit in the way of cloning one that is
already finished.
"""

from __future__ import annotations

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.cds_cloning import CdsCloningPanel
from cloneone.desktop.tools.cds_primers import AiReviewPanel, SuggestedPrimersPanel
from cloneone.desktop.tools.construct_review import ConstructReviewPanel
from cloneone.desktop.tools.screen import ToolScreen
from cloneone.services.cloning_tables import CLONING_METHOD_NOTE
from cloneone.services.reading_frame import FRAME_SCOPE_NOTE

METHOD = (
    "<b>Cloning method and limitations</b><br>"
    f"&bull; {CLONING_METHOD_NOTE}<br>"
    f"&bull; {FRAME_SCOPE_NOTE}"
)
NOT_DNA = "CDS Expression Cloning runs on a DNA coding sequence."
OPTIMIZE_FIRST = (
    "This gene has not been through GOI Optimization. Cloning it as it stands is fine; open GOI "
    "Optimization in the Sequence group first if you want it designed for an expression host."
)


class CdsExpressionScreen(ToolScreen):
    route = "cds-expression-cloning"
    title = "CDS Expression Cloning"
    description = (
        "Clone a coding sequence into a vector, check that the junction keeps it in frame, then "
        "validate the construct and design its primers."
    )
    method_text = METHOD
    input_title = "1  Gene of interest"
    # The gene is already in hand, so there is nothing to calculate first.
    needs_run = False

    def __init__(self, store, item_id=None, parent=None):
        self.cloning_panel = None
        self.review_panel = None
        self.primers_panel = None
        self.ai_panel = None
        self.construct = None
        self.preferred_method = ""
        super().__init__(store, item_id=item_id, parent=parent)

    def set_cloning_method(self, method: str) -> None:
        """Open on this strategy, now or when the cloning stage appears."""

        self.preferred_method = str(method or "")
        panel = self.cloning_panel
        if panel is not None:
            index = panel.method_box.findData(self.preferred_method)
            if index >= 0:
                panel.method_box.setCurrentIndex(index)

    # -- the gene ----------------------------------------------------------

    def gene_name(self) -> str:
        return self.document.name if self.document else ""

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, NOT_DNA)
            self.clear_results()
            return
        self.run_bar.set_ready(False, "")
        self._build_workflow(document)

    def _build_workflow(self, document) -> None:
        """The cloning stage opens straight away on the gene that was handed in."""

        self.clear_results()
        self.cloning_panel = None
        self.review_panel = None
        self.primers_panel = None
        self.ai_panel = None
        self.construct = None

        self.notice.inform(OPTIMIZE_FIRST)
        self.cloning_panel = CdsCloningPanel(self.store)
        self.cloning_panel.saveRequested.connect(
            lambda output: self.resultProduced.emit(output, self.input_ids())
        )
        self.cloning_panel.constructReady.connect(self._on_construct)
        self.add_result_widget(self.cloning_panel)
        self.cloning_panel.set_optimized_goi(document.sequence, document.name)
        if self.preferred_method:
            self.set_cloning_method(self.preferred_method)
        self.method_box.setText(METHOD)

    # -- the construct, then its primers and the optional review -----------

    def _on_construct(self, construct) -> None:
        """A finished construct goes to its primers first, then to validation.

        Validation is the last step: the primers are designed from the construct
        the cloning stage produced, and the construct is then read in full.
        """

        self.construct = construct
        self._build_last_stages(construct)
        if self.review_panel is None:
            self.review_panel = ConstructReviewPanel(rna=False)
            self.review_panel.saveRequested.connect(
                lambda output: self.resultProduced.emit(output, self.input_ids())
            )
            self.add_result_section("Final Construct Validation", self.review_panel, shown=True)
        self.review_panel.load(
            construct,
            circular=(construct.metadata or {}).get("topology") == "circular",
            frame_anchor=self._reading_anchor(),
        )

    def _reading_anchor(self) -> int | None:
        """The base whose frame the finished construct is read in, if known.

        It comes from the junction's reading-frame check: the element driving
        translation into the gene, or, where there is none, the gene's own first
        base. The view translates the plus strand, so a cassette read on the
        minus strand keeps the annotation's own frame.
        """

        check = self.frame_check()
        if check is not None and check.strand != 1:
            return None
        if check is not None and check.driver_start_1b:
            return int(check.driver_start_1b) - 1
        # No upstream coding element: the gene's own first base sets the frame,
        # so its codons are read as codons wherever the junction placed it.
        gene = self.document.sequence if self.document else ""
        if gene and self.construct is not None:
            found = self.construct.sequence.upper().find(gene[:30].upper())
            if found >= 0:
                return found
        return None

    def _build_last_stages(self, construct) -> None:
        """Suggested primers, then the optional AI review, before validation."""

        if self.primers_panel is None:
            self.primers_panel = SuggestedPrimersPanel()
            self.primers_panel.saveRequested.connect(
                lambda output: self.resultProduced.emit(output, self.input_ids())
            )
            self.add_result_section("Suggested Cloning Primers", self.primers_panel, shown=False)
            self.ai_panel = AiReviewPanel()
            self.ai_panel.saveRequested.connect(
                lambda output: self.resultProduced.emit(output, self.input_ids())
            )
            self.add_result_section("AI Review", self.ai_panel, shown=False)
        self.primers_panel.load(
            construct,
            name=str((construct.metadata or {}).get("goi_name") or self.gene_name()),
            topology=str((construct.metadata or {}).get("topology") or "circular"),
            cloning_method=self.cloning_panel.method(),
            rows=self.cloning_panel.primer_rows,
        )

    # -- the frame's own note ----------------------------------------------

    def frame_check(self):
        """The reading-frame finding for the junction now planned."""

        return self.cloning_panel.frame_check if self.cloning_panel else None

    def run(self, document, settings):  # the screen calculates nothing of its own
        return

    def show_results(self, result) -> None:
        return
