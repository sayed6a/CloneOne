"""RNA CDS as a native screen: cloning a prepared RNA cassette.

The cassette arrives ready — an item from the library, or the one RNA Gene
Optimization hands over — and this screen clones it: a vector from the
library, one of the four strategies, then the finished construct and its
validation.

Preparing the cassette is RNA Gene Optimization's work, in the Sequence
group, so that it does not sit in the way of cloning one that is finished.
"""

from __future__ import annotations

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.tools.construct_review import ConstructReviewPanel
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
    description = (
        "Clone a prepared RNA cassette into a vector, then validate the finished construct."
    )
    method_text = METHOD
    input_title = "1  RNA cassette"
    # The cassette is already in hand, so there is nothing to calculate first.
    needs_run = False

    def __init__(self, store, item_id=None, parent=None):
        self.cloning_panel = None
        self.review_panel = None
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

    def on_item_loaded(self, document) -> None:
        if document.molecule_type not in (MoleculeType.DNA, MoleculeType.RNA):
            self.run_bar.set_ready(False, NOT_NUCLEIC)
            self.clear_results()
            return
        self.run_bar.set_ready(False, "")
        self._build_workflow(document)

    def _build_workflow(self, document) -> None:
        """The cloning stage opens straight away on the cassette handed in."""

        self.clear_results()
        self.cloning_panel = None
        self.review_panel = None
        self.construct = None
        self.handoff_button = None

        self.notice.inform(PREPARE_FIRST)
        self.cassette = SequenceDocument(
            name=document.name,
            sequence=document.sequence.replace("U", "T").replace("u", "t"),
            molecule_type=MoleculeType.DNA,
            topology="linear",
            features=list(document.features),
        )
        self.cloning_panel = RnaCloningPanel(self.store)
        self.cloning_panel.saveRequested.connect(
            lambda output: self.resultProduced.emit(output, self.input_ids())
        )
        self.cloning_panel.constructReady.connect(self._on_construct)
        self.add_result_widget(self.cloning_panel)
        # No plan travels with an imported cassette: the panel asks for the
        # sites it needs instead of taking them from a planned architecture.
        self.cloning_panel.set_cassette(self.cassette, None)
        if self.preferred_method:
            self.set_cloning_method(self.preferred_method)
        self.method_box.setText(METHOD)

    # -- the construct -----------------------------------------------------

    def _on_construct(self, construct) -> None:
        """The ligated construct goes straight into its validation stage."""

        self.construct = construct
        if self.review_panel is None:
            self.review_panel = ConstructReviewPanel(rna=True)
            self.review_panel.saveRequested.connect(
                lambda output: self.resultProduced.emit(output, self.input_ids())
            )
            self.add_result_section("Final Construct Validation", self.review_panel, shown=True)
        self.review_panel.load(
            construct, circular=(construct.metadata or {}).get("topology") == "circular"
        )
        if self.handoff_button is not None:
            return
        self.handoff_button = plain_button("Open this construct in Illustrate")
        self.handoff_button.clicked.connect(self._hand_off)
        self.add_result_widget(self.handoff_button)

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
