"""RNA CDS as a native screen: cloning a prepared RNA cassette.

The cassette arrives ready — an item from the library, or the one RNA Gene
Optimization hands over — and this screen clones it: a vector from the
library, one of the four strategies, then the finished construct.

The settings pane holds what is to be run; every step the run produces goes
to the output pane, each its own section with its own tick. Reading the
finished construct base by base is Final Construct Annotation's work, in the
Construct Annotation group, so it is not repeated here.

Preparing the cassette is RNA Gene Optimization's work, in the Sequence
group, so that it does not sit in the way of cloning one that is finished.
"""

from __future__ import annotations

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.tools.rna_cloning import RnaCloningPanel
from cloneone.desktop.tools.screen import ToolScreen
from cloneone.desktop.tools.widgets import plain_button
from cloneone.services.cloning_tables import CLONING_METHOD_NOTE

METHOD = (
    "<b>Cloning method and limitations</b><br>"
    f"&bull; {CLONING_METHOD_NOTE}<br>"
    "&bull; The cassette is cloned as it was prepared: no promoter, terminator or processing "
    "sequence is supplied by CloneOne, and primary-transcript boundaries stay UNVERIFIED until "
    "initiation and termination are defined on the chosen vector."
)
NOT_NUCLEIC = "RNA CDS runs on the DNA cassette that carries the RNA gene."
PREPARE_FIRST = (
    "This sequence has not been through RNA Gene Optimization. Cloning it as it stands is fine; "
    "open RNA Gene Optimization in the Sequence group first to plan the expression architecture "
    "and assemble the cassette."
)


class RnaExpressionScreen(ToolScreen):
    route = "rna-expression-cloning"
    title = "RNA CDS"
    description = "Clone a prepared RNA cassette into a vector and read the finished construct."
    method_text = METHOD
    input_title = "1  RNA cassette"
    # Both molecules are loaded in the stage's own tabs.
    needs_run = False
    shows_input = False

    def __init__(self, store, item_id=None, parent=None):
        self.cloning_panel = None
        self.cassette = None
        self.construct = None
        self.handoff_button = None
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

    # -- the cassette ------------------------------------------------------

    def build_settings(self) -> None:
        """The cloning stage is the tool, and loads both molecules itself."""

        self.cloning_panel = RnaCloningPanel(self.store)
        # Every step of the run is shown in the output pane, not under the
        # settings that started it.
        self.cloning_panel.set_output(self)
        self.cloning_panel.saveRequested.connect(
            lambda output: self.resultProduced.emit(output, self.input_ids())
        )
        self.cloning_panel.constructReady.connect(self._on_construct)
        self.settings_widget(self.cloning_panel)
        self.notice.inform(PREPARE_FIRST)
        self.method_box.setText(METHOD)

    def on_item_loaded(self, document) -> None:
        """A cassette handed over by RNA Gene Optimization goes into its tab."""

        if document.molecule_type not in (MoleculeType.DNA, MoleculeType.RNA):
            self.run_bar.set_ready(False, NOT_NUCLEIC)
            return
        self.run_bar.set_ready(False, "")
        self.cassette = SequenceDocument(
            name=document.name,
            sequence=document.sequence.replace("U", "T").replace("u", "t"),
            molecule_type=MoleculeType.DNA,
            topology="linear",
            features=list(document.features),
        )
        # No plan travels with an imported cassette: the panel asks for the
        # sites it needs instead of taking them from a planned architecture.
        self.cloning_panel.set_cassette(self.cassette, None)
        if self.preferred_method:
            self.set_cloning_method(self.preferred_method)
        self.notice.inform(PREPARE_FIRST)

    # -- the construct -----------------------------------------------------

    def _on_construct(self, construct) -> None:
        """The ligated construct is in the output; offer to illustrate it."""

        self.construct = construct
        if self.handoff_button is not None:
            return
        self.handoff_button = plain_button("Open this construct in Illustrate")
        self.handoff_button.clicked.connect(self._hand_off)
        self.add_result_widget(self.handoff_button)

    def on_results_cleared(self) -> None:
        """The output was emptied, so every widget that was in it is gone."""

        self.handoff_button = None

    def on_reset(self) -> None:
        """The cassette and the vector are loaded here, so both are let go."""

        self.cassette = None
        self.construct = None
        self.preferred_method = ""
        if self.cloning_panel is not None:
            self.cloning_panel.clear_inputs()
        self.notice.inform(PREPARE_FIRST)
        if self.cloning_panel is not None:
            self.cloning_panel.forget_output_sections()

    def _hand_off(self) -> None:
        if self.construct is None:
            return
        document = SequenceDocument(
            name=str((self.construct.metadata or {}).get("goi_name") or self.cassette.name)
            + "_construct",
            sequence=self.construct.sequence,
            molecule_type=MoleculeType.DNA,
            topology=str((self.construct.metadata or {}).get("topology") or "circular"),
            features=list(self.construct.features),
        )
        self.handoffRequested.emit(
            "plasmid-map",
            {
                "document": document,
                "label": f"{document.name} · construct, not saved yet",
                "input_ids": self.input_ids(),
            },
        )

    def run(self, document, settings):  # the screen calculates nothing of its own
        return

    def show_results(self, result) -> None:
        return
