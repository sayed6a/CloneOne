"""CDS Expression Cloning as a native screen.

The gene arrives ready: either an item from the library or the sequence GOI
Optimization hands over. From there the screen is the cloning workflow — join
the gene to a vector, check the junction's reading frame, read the digested and
ligated sequences, draw the construct's map, design its primers, and optionally
prepare an AI review request.

The settings pane holds what is to be run; everything the run produces goes
to the output pane, each step its own section with its own tick: the prepared
GOI, the digested sequences, the cloned vector, the final map, the suggested
primers and the AI review. Reading the finished construct base by base is
Final Construct Annotation's work, in the Construct Annotation group, so it
is not repeated here.

Designing and codon-optimizing the gene is GOI Optimization's work, in the
Sequence group, so that it does not sit in the way of cloning one that is
already finished.
"""

from __future__ import annotations

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.cds_cloning import CdsCloningPanel
from cloneone.desktop.tools.cds_primers import AiReviewPanel, SuggestedPrimersPanel
from cloneone.desktop.tools.screen import ToolScreen
from cloneone.services import frame_integrity as science_frame_integrity
from cloneone.services.cloning_tables import CLONING_METHOD_NOTE
from cloneone.services.frame_integrity import INTEGRITY_SCOPE

METHOD = (
    "<b>Cloning method and limitations</b><br>"
    f"&bull; {CLONING_METHOD_NOTE}<br>"
    f"&bull; {INTEGRITY_SCOPE}"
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
    method_sources = (science_frame_integrity,)
    input_title = "1  Gene of interest"
    # Both molecules are loaded in the stage's own tabs.
    needs_run = False
    shows_input = False

    def __init__(self, store, item_id=None, parent=None):
        self.cloning_panel = None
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

    def build_settings(self) -> None:
        """The cloning stage is the tool: it is there before anything is loaded.

        The plasmid and the gene are loaded in its own two tabs, so this screen
        asks for neither of them itself.
        """

        self.cloning_panel = CdsCloningPanel(self.store)
        # Every step of the run is shown in the output pane, not under the
        # settings that started it.
        self.cloning_panel.set_output(self)
        self.cloning_panel.saveRequested.connect(
            lambda output: self.resultProduced.emit(output, self.input_ids())
        )
        self.cloning_panel.constructReady.connect(self._on_construct)
        self.settings_widget(self.cloning_panel)
        self.notice.inform(OPTIMIZE_FIRST)
        self.method_box.setText(METHOD)

    def on_item_loaded(self, document) -> None:
        """A gene handed over by another tool goes straight into the GOI tab."""

        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, NOT_DNA)
            return
        self.run_bar.set_ready(False, "")
        self.cloning_panel.set_optimized_goi(document.sequence, document.name)
        if self.preferred_method:
            self.set_cloning_method(self.preferred_method)
        self.notice.inform(OPTIMIZE_FIRST)

    # -- the construct, then its primers and the optional review -----------

    def _on_construct(self, construct) -> None:
        """A finished construct goes to its primers and its optional review."""

        self.construct = construct
        self._build_last_stages(construct)

    def on_results_cleared(self) -> None:
        """The output was emptied, so every panel that was in it is gone."""

        self.primers_panel = None
        self.ai_panel = None
        if self.cloning_panel is not None:
            self.cloning_panel.forget_output_sections()

    def on_reset(self) -> None:
        """Both molecules are loaded in this screen's own tabs, so both are let go."""

        self.construct = None
        self.preferred_method = ""
        if self.cloning_panel is not None:
            self.cloning_panel.clear_inputs()
        self.notice.inform(OPTIMIZE_FIRST)

    def _build_last_stages(self, construct) -> None:
        """Suggested primers, then the optional AI review."""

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

    def run(self, document, settings):  # the screen calculates nothing of its own
        return

    def show_results(self, result) -> None:
        return
