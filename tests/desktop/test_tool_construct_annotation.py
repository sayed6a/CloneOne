"""Final Construct Annotation: a finished construct, read from the library.

The review panel itself is covered by the cloning tools' tests. These hold
what is new: that a construct can be reached without cloning it again, that
it is read in the gene's own frame, and that what comes out is saved beside
what went in rather than over it.
"""

from __future__ import annotations

import pytest

from cloneone.desktop.tools.construct_annotation import ConstructAnnotationScreen

GENE = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGG"
    "TATAAATGGGCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATTAA"
)
BEFORE = "TTGACAATTAATCATCGGCTCGTATAATGTGTGGAATTGTGAGCGGATAACAATTTCACACAGGAAACAG"
AFTER = "GCTTGGATTCTCACCAATAAAAAACGCCCGGCGGCAACCGAGCGTTCTGAACAAATCCAGATGGAGTTCTGAGG"
CONSTRUCT = BEFORE + GENE + AFTER


@pytest.fixture
def construct_item(library, write_genbank):
    project = library.create_project("Cloning run")
    folder = library.create_folder(project, "Constructs")
    write_genbank(
        library.root / folder / "pET26b-fimH.gb",
        CONSTRUCT,
        topology="circular",
        features=(
            ("promoter", 0, len(BEFORE), 1, "T7 promoter"),
            ("CDS", len(BEFORE), len(BEFORE) + len(GENE), 1, "fimH"),
            ("terminator", len(BEFORE) + len(GENE), len(CONSTRUCT), 1, "T7 terminator"),
        ),
    )
    library.scan()
    return library.index.by_path(f"{folder}/pET26b-fimH.gb")


@pytest.fixture
def screen(qtbot, library, construct_item):
    widget = ConstructAnnotationScreen(library, item_id=construct_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _read(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=60000):
        screen.run_bar.button.click()


def test_a_construct_is_reached_from_the_library_without_cloning_it_again(screen, qtbot):
    assert screen.run_bar.button.isEnabled()
    assert "circular" in screen.summary_note.text()
    assert "3 annotated features" in screen.summary_note.text()
    _read(screen, qtbot)
    panel = screen.review_panel
    assert panel is not None
    assert len(panel.construct.sequence) == len(CONSTRUCT)
    assert [feature.get("label") for feature in panel.construct.features] == [
        "T7 promoter",
        "fimH",
        "T7 terminator",
    ]


def test_the_construct_is_read_in_the_genes_own_frame(screen, qtbot):
    """The record starts where it starts; the gene decides the codons."""

    screen.show()
    qtbot.wait(1)
    _read(screen, qtbot)
    panel = screen.review_panel
    # The promoter is not a whole number of codons, so reading from base 1
    # would read the gene out of frame.
    assert len(BEFORE) % 3 != 0
    assert panel.frame_anchor == len(BEFORE)
    assert panel.gene_sequence == GENE
    assert panel.frame_box.currentText() == f"+{len(BEFORE) % 3 + 1}"


def test_what_is_saved_is_named_beside_the_original_not_over_it(screen, qtbot, library):
    _read(screen, qtbot)
    panel = screen.review_panel
    assert panel.name_field.text() == "pET26b-fimH annotated"
    # The GenBank it exports carries the construct, under that name.
    genbank = panel.exports()["genbank"]
    assert "LOCUS" in genbank
    assert GENE[:30].lower() in genbank.lower().replace("\n", "").replace(" ", "")


def test_the_annotated_construct_is_saved_into_the_sequence_library(library, construct_item):
    """A .gb is a sequence, so it lands beside the record it came from."""

    assert library.library_for_file("pET26b-fimH annotated.gb") == "Sequence Library"
    assert library.library_for_file("pET26b-fimH annotated.tiff") == "Annotation Library"
    folder = construct_item.rel_path.rsplit("/", 1)[0]
    assert library.folder_for_file(folder, "x.gb") == folder
    assert library.folder_for_file(folder, "x.tiff") == (
        "Annotation Library/Cloning run/Constructs"
    )


def test_a_protein_record_is_refused_by_name(qtbot, library):
    project = library.create_project("Proteins")
    record = library.new_sequence(project, "FimH protein", "MSHIQRETSCSRPRLNSNMDADLYG")
    widget = ConstructAnnotationScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "DNA or RNA" in widget.notice.text()


# -- the construct in the workbench ----------------------------------------


def test_the_construct_opens_in_the_plasmid_workbench(screen, qtbot):
    """The ring, the line and the bases, on the construct that was read."""

    from cloneone.desktop.workbench import PlasmidWorkbench

    _read(screen, qtbot)
    bench = screen.workbench
    assert isinstance(bench, PlasmidWorkbench)
    assert bench.model.sequence == CONSTRUCT
    assert bench.model.is_circular
    assert [feature.get("label") for feature in bench.model.features] == [
        "T7 promoter",
        "fimH",
        "T7 terminator",
    ]


def test_this_tool_keeps_the_annotation_editor(screen, qtbot):
    """Correcting what the cloning produced is this tool's whole purpose.

    The plain workbench a library item opens in leaves the editor off, so the
    one place an annotation can be renamed, moved or deleted has to be here.
    """

    _read(screen, qtbot)
    panel = screen.workbench.panel
    assert panel is not None
    index = next(
        i
        for i, feature in enumerate(screen.workbench.model.features)
        if feature.get("label") == "fimH"
    )
    screen.workbench.select_feature(index)
    assert panel.title.text() == "fimH"
    panel.name_field.setText("fimH corrected")
    panel.apply_button.click()
    assert screen.workbench.model.features[index]["label"] == "fimH corrected"


def test_the_review_does_not_edit_the_bases_as_well(screen, qtbot):
    """One construct, one editor: two would be two constructs before long."""

    _read(screen, qtbot)
    panel = screen.review_panel
    assert panel.track is not None
    assert panel.track.isHidden()
    assert panel.edit_buttons.isHidden()
    assert "workbench above" in panel.editor_caption.text()
    # The measurement is still there; the note is added to it, not over it.
    assert f"{len(CONSTRUCT):,} bp" in panel.editor_caption.text()


def test_an_edit_in_the_workbench_is_what_the_review_then_reads(screen, qtbot):
    _read(screen, qtbot)
    panel = screen.review_panel
    assert len(panel.construct.sequence) == len(CONSTRUCT)
    screen.workbench.apply_edit({"action": "insert", "start": 5, "text": "GGGGGG"})
    assert len(screen.workbench.model.sequence) == len(CONSTRUCT) + 6
    screen.reread_now()
    assert len(panel.construct.sequence) == len(CONSTRUCT) + 6
    assert panel.construct.sequence[5:11] == "GGGGGG"
    # And the note is still there after the reload.
    assert "workbench above" in panel.editor_caption.text()


def test_a_deletion_moves_the_annotations_the_review_reports(screen, qtbot):
    _read(screen, qtbot)
    screen.workbench.apply_edit({"action": "delete", "start": 0, "end": 10})
    screen.reread_now()
    gene = next(
        feature
        for feature in screen.review_panel.construct.features
        if feature.get("label") == "fimH"
    )
    assert int(gene["start"]) == len(BEFORE) - 10


def test_the_review_waits_for_the_typing_to_stop_before_reading_again(screen, qtbot):
    """Typing is one edit a keystroke; reading back is a fifth of a second."""

    _read(screen, qtbot)
    panel = screen.review_panel
    for index, base in enumerate("GATTACA"):
        screen.workbench.apply_edit({"action": "insert", "start": 5 + index, "text": base})
    # Not yet: the timer is still running, and the review is of what it had.
    assert len(panel.construct.sequence) == len(CONSTRUCT)
    assert screen._reread_timer.isActive()
    qtbot.waitUntil(lambda: not screen._reread_timer.isActive(), timeout=3000)
    assert len(panel.construct.sequence) == len(CONSTRUCT) + 7
    assert panel.construct.sequence[5:12] == "GATTACA"


def test_saving_from_the_workbench_is_a_new_record_beside_the_original(screen, qtbot):
    _read(screen, qtbot)
    screen.workbench.apply_edit({"action": "insert", "start": 5, "text": "AAA"})
    with qtbot.waitSignal(screen.resultProduced, timeout=5000) as caught:
        screen.workbench.save_button.click()
    output, _ids = caught.args
    assert output.file_name == "pET26b-fimH_annotated.gb"
    text = output.data.decode("utf-8")
    assert "LOCUS" in text
    assert "fimH" in text


def test_the_workbench_tools_reach_this_construct_too(screen, qtbot):
    """The restriction finder reads the construct the screen is holding."""

    _read(screen, qtbot)
    tools = screen.workbench.tools
    tools.scan()
    found = {row["enzyme"] for row in tools.sites()}
    # The gene carries a XhoI site, CTCGAG.
    assert "XhoI" in found
    site = next(row for row in tools.sites() if row["enzyme"] == "XhoI")
    assert CONSTRUCT[site["recognition_start_0b"] : site["recognition_end_0b"]] == "CTCGAG"


# -- the name a construct is shown under -----------------------------------


@pytest.fixture
def legacy_item(library):
    """A record an older CloneOne wrote: its LOCUS line is the program's name.

    Until this release the GenBank exporter put ``CloneOne`` in the LOCUS
    line, so every such file reads back under that name. The saved name is
    the one on the record in the library, and that is the one a person
    recognises, so it is the one the screen has to use.
    """

    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    project = library.create_project("Older run")
    folder = library.create_folder(project, "Constructs")
    record = SeqRecord(Seq(CONSTRUCT), id="CloneOne", name="CloneOne", description="CloneOne")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "circular"
    record.features.append(
        SeqFeature(
            FeatureLocation(len(BEFORE), len(BEFORE) + len(GENE), strand=1),
            type="CDS",
            qualifiers={"label": ["fimH"]},
        )
    )
    path = library.root / folder / "pET26b-fimH-v1.gb"
    path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(record, path, "genbank")
    library.scan()
    return library.index.by_path(f"{folder}/pET26b-fimH-v1.gb")


def test_the_construct_is_named_as_it_was_saved_not_as_the_file_says(qtbot, library, legacy_item):
    """The library record's name wins over the name inside the file."""

    screen = ConstructAnnotationScreen(library, item_id=legacy_item.item_id)
    qtbot.addWidget(screen)
    assert screen.document is not None
    # The file really does read back under the program's name.
    assert screen.document.name == "CloneOne"
    assert screen.construct_name() == "pET26b-fimH-v1"


def test_the_saved_name_titles_the_illustration_and_the_map(qtbot, library, legacy_item):
    """Nothing a person sees is titled 'CloneOne' rather than their construct."""

    screen = ConstructAnnotationScreen(library, item_id=legacy_item.item_id)
    qtbot.addWidget(screen)
    with qtbot.waitSignal(screen.runFinished, timeout=60000):
        screen.run_bar.button.click()
    assert screen.review_panel.construct_name() == "pET26b-fimH-v1 annotated"
    assert screen.workbench.map_view.title() == "pET26b-fimH-v1"
