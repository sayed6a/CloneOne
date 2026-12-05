"""The workbench where CloneOne reaches it: the sequence window and a handoff.

Two things are checked here rather than the editing itself. One: a sequence
opened from the library gets the editable view, and what it saves is a new
annotated record, never the file it was opened from. Two: a tool holding a
construct that has no library item yet can hand that record to the workbench.
"""

from __future__ import annotations

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.main_window import WORKBENCH_ROUTE
from cloneone.desktop.sequence_window import SequenceWindow
from cloneone.desktop.workbench import PlasmidWorkbench

GENE = "ATG" + "AAACCCGGGACT" * 10 + "TAA"
SEQUENCE = "ACGT" * 50 + GENE + "TTAG" * 50


def document(topology: str = "circular", molecule=MoleculeType.DNA) -> SequenceDocument:
    return SequenceDocument(
        name="pINT",
        sequence=SEQUENCE,
        molecule_type=molecule,
        topology=topology,
        features=[
            {"type": "CDS", "label": "test gene", "start": 200, "end": 200 + len(GENE), "strand": 1}
        ],
    )


@pytest.fixture
def window(qtbot) -> SequenceWindow:
    widget = SequenceWindow(document(), "pINT")
    qtbot.addWidget(widget)
    widget.resize(1100, 740)
    return widget


def _tabs(widget) -> list[str]:
    return [widget.tabs.tabText(index) for index in range(widget.tabs.count())]


# -- the sequence window ----------------------------------------------------


def test_a_nucleic_acid_record_opens_on_the_workbench(window):
    assert _tabs(window)[0] == "Workbench"
    assert isinstance(window.workbench, PlasmidWorkbench)
    assert window.workbench.model.sequence == SEQUENCE


def test_the_workbench_reads_the_record_it_was_opened_with(window):
    assert window.workbench.model.name == "pINT"
    assert window.workbench.model.is_circular
    assert [f["label"] for f in window.workbench.model.features] == ["test gene"]


def test_a_protein_record_gets_no_workbench(qtbot):
    widget = SequenceWindow(
        SequenceDocument(name="p", sequence="MKPGTMKPGT", molecule_type=MoleculeType.PROTEIN),
        "protein",
    )
    qtbot.addWidget(widget)
    assert "Workbench" not in _tabs(widget)
    assert _tabs(widget) == ["Sequence", "Restriction map", "Illustration"]


def test_the_reading_tabs_are_all_still_there(window):
    assert _tabs(window) == [
        "Workbench",
        "Sequence and translation",
        "Restriction map",
        "Illustration",
    ]


def test_the_reading_track_is_untouched_by_the_workbench(window):
    """The reading view still reads: dragging moves it, it does not select."""

    assert window.track.drag_action() == "pan"
    assert window.track.edit_mode() == "local"
    assert window.workbench.editor.drag_action() == "select"
    assert window.workbench.editor.edit_mode() == "request"


# -- what saving an edit produces ------------------------------------------


def test_an_edited_construct_is_saved_as_a_new_annotated_record(window, qtbot):
    window.workbench.editor.set_caret(0)
    window.workbench.editor.insert_text("ACGTACGTAC")
    with qtbot.waitSignal(window.saveRequested) as caught:
        window.workbench.save_button.click()
    output = caught.args[0]
    assert output.file_name == "pINT_edited.gb"
    assert output.mime == "text/plain"
    text = output.data.decode("utf-8")
    assert text.startswith("LOCUS")
    assert "circular" in text.splitlines()[0]
    assert f"{len(SEQUENCE) + 10} bp" in text.splitlines()[0]


def test_the_edited_record_carries_the_remapped_annotation(window, qtbot):
    window.workbench.editor.set_caret(0)
    window.workbench.editor.insert_text("ACGTACGTAC")
    with qtbot.waitSignal(window.saveRequested) as caught:
        window.workbench.save_button.click()
    text = caught.args[0].data.decode("utf-8")
    # The gene began at base 201 and ran 126 bases; ten went in in front of it.
    assert "CDS             211..336" in text
    assert '/label="test gene"' in text


def test_the_record_opened_from_is_left_exactly_as_it_was(window, qtbot):
    original = window.document.sequence
    window.workbench.editor.set_caret(0)
    window.workbench.editor.insert_text("ACGTACGTAC")
    with qtbot.waitSignal(window.saveRequested):
        window.workbench.save_button.click()
    assert window.document.sequence == original
    assert window.document.length == len(SEQUENCE)


def test_an_rna_record_is_saved_as_fasta_because_genbank_here_is_dna(qtbot):
    widget = SequenceWindow(document(molecule=MoleculeType.RNA), "rna")
    qtbot.addWidget(widget)
    widget.workbench.editor.set_caret(0)
    widget.workbench.editor.insert_text("ACGU")
    outputs = []
    widget.saveRequested.connect(outputs.append)
    widget.workbench.save_button.click()
    assert outputs[0].file_name.endswith(".fasta")
    assert outputs[0].data.decode("utf-8").startswith(">pINT")


# -- handing a drafted construct to the workbench -------------------------


class _Host:
    """Stands in for the window: the handoff is tested, not the whole app."""

    def __init__(self):
        self.opened: list[tuple[object, str]] = []

    def open_workbench(self, document, name: str = "") -> None:
        self.opened.append((document, name))


def test_a_tool_can_hand_its_construct_to_the_workbench():
    from cloneone.desktop.main_window import MainWindow

    host = _Host()
    MainWindow._on_tool_handoff(
        host, WORKBENCH_ROUTE, {"document": document(), "label": "final construct"}
    )
    assert [name for _, name in host.opened] == ["final construct"]
    assert host.opened[0][0].sequence == SEQUENCE


def test_a_handoff_with_no_record_opens_nothing():
    from cloneone.desktop.main_window import MainWindow

    host = _Host()
    MainWindow._on_tool_handoff(host, WORKBENCH_ROUTE, None)
    assert host.opened == []


def test_the_route_is_not_a_tool_in_the_catalogue():
    """It opens a window, not a tool, so the catalogue must not claim it."""

    from cloneone.desktop.tool_catalog import entry_for_route

    with pytest.raises(KeyError):
        entry_for_route(WORKBENCH_ROUTE)
