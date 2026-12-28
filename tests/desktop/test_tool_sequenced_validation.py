"""Sequenced Construct Validation as a native screen."""

from pathlib import Path

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.sequenced_validation import SequencedValidationScreen
from cloneone.services.verification_tables import (
    VERIFICATION_MODES,
    clone_summary_rows,
    conflict_rows,
    coverage_metrics,
    read_alignment_rows,
    reference_component_rows,
    variant_rows,
)

ROOT = Path(__file__).resolve().parents[2]
TOKEN = "desktop-test-token"

GOI = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTGAAACAT"
    "GGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCGACCATC"
)
CONSTRUCT = ("ACGT" * 50) + GOI + ("TGCA" * 50)
GOI_START = 200
GOI_END = GOI_START + len(GOI)


@pytest.fixture(autouse=True)
def desktop_env(library, monkeypatch):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


@pytest.fixture
def expected_item(library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "Verify")
    write_genbank(
        library.root / folder / "expected.gb",
        CONSTRUCT,
        topology="circular",
        features=(("CDS", GOI_START, GOI_END, 1, "KanR"),),
    )
    # Two clones, two overlapping reads each; clone02 carries one substitution.
    for clone in ("clone01", "clone02"):
        for index, (start, end) in enumerate(((120, 460), (380, 620)), start=1):
            read = CONSTRUCT[start:end]
            if clone == "clone02" and index == 1:
                read = read[:120] + ("A" if read[120] != "A" else "C") + read[121:]
            (library.root / folder / f"{clone}_read{index}.fasta").write_text(
                f">{clone}_read{index}\n{read}\n", encoding="utf-8"
            )
    library.scan()
    return library.index.by_path(f"{folder}/expected.gb")


@pytest.fixture
def screen(qtbot, library, expected_item):
    widget = SequencedValidationScreen(library, item_id=expected_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _add_reads(screen, library) -> None:
    screen.read_ids = [
        record.item_id for record in library.index.all_items() if record.rel_path.endswith(".fasta")
    ]
    screen._read_sequences()


def _group_by_clone(screen) -> None:
    for row in range(screen.read_table.row_count()):
        name = str(screen.read_table.rows()[row]["Read"])
        screen.read_table.set_cell(row, "Clone", name.split("_read")[0])


def _run(widget, qtbot):
    with qtbot.waitSignal(widget.runFinished, timeout=120000):
        widget.run_bar.button.click()


def test_the_modes_are_the_services_modes(screen):
    modes = [screen.mode_box.itemText(i) for i in range(screen.mode_box.count())]
    assert modes == list(VERIFICATION_MODES)
    assert screen.mode() == VERIFICATION_MODES[0]


def test_the_expected_construct_offers_its_goi_annotation(screen):
    labels = [screen.goi_box.itemText(i) for i in range(screen.goi_box.count())]
    assert labels[0] == "Whole construct"
    assert "KanR" in labels[1]
    assert screen.junctions() == (GOI_START, GOI_END)
    assert [
        screen.reference_table.row_at(i) for i in range(screen.reference_table.row_count())
    ] == reference_component_rows(screen.regions())


def test_a_construct_without_a_goi_says_so(qtbot, library, write_genbank, desktop_env):
    project = library.create_project("Q")
    folder = library.create_folder(project, "Verify")
    write_genbank(library.root / folder / "bare.gb", CONSTRUCT, topology="circular")
    library.scan()
    record = library.index.by_path(f"{folder}/bare.gb")
    widget = SequencedValidationScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert widget.goi_box.count() == 1
    assert widget.goi_notice.level() == "warning"
    assert widget.junctions() == (0, len(CONSTRUCT))


def test_sanger_verification_waits_for_reads(screen):
    assert not screen.run_bar.button.isEnabled()
    assert "sequencing results" in screen.run_bar.status_label.text()
    assert screen.run_bar.button.text() == "Align and verify all Sanger reads"


def test_reads_are_trimmed_as_the_settings_say(screen, library):
    _add_reads(screen, library)
    assert len(screen.reads) == 4
    first = screen.reads[0]
    assert first["Trimmed length"] == first["Original length"] - 15 - 20
    screen.trim_first.setValue(0)
    screen.trim_last.setValue(0)
    first = screen.reads[0]
    assert first["Trimmed length"] == first["Original length"]


def test_the_clone_of_each_read_can_be_changed(screen, library):
    _add_reads(screen, library)
    # Every read starts in its own group, because each file is named for it.
    assert len(set(screen.clone_of().values())) == 4
    _group_by_clone(screen)
    assert set(screen.clone_of().values()) == {"clone01", "clone02"}


def test_the_clone_verdicts_are_the_services_verdicts(screen, library, qtbot):
    _add_reads(screen, library)
    _group_by_clone(screen)
    _run(screen, qtbot)
    assert [result["Clone"] for result in screen.clone_results] == ["clone01", "clone02"]
    assert [
        screen.clone_table.row_at(i) for i in range(screen.clone_table.row_count())
    ] == clone_summary_rows(screen.clone_results)
    assert screen.metrics.pairs() == [
        ("PASS", str(sum(r["Result"] == "PASS" for r in screen.clone_results))),
        ("WARNING", str(sum(r["Result"] == "WARNING" for r in screen.clone_results))),
        ("FAIL", str(sum(r["Result"] == "FAIL" for r in screen.clone_results))),
        ("Clone groups", "2"),
    ]
    # The clone with the substitution is not called the same as the clean one.
    verdicts = {r["Clone"]: r["Mean identity %"] for r in screen.clone_results}
    assert verdicts["clone01"] > verdicts["clone02"]


def test_the_read_map_coverage_and_reads_are_shown(screen, library, qtbot):
    _add_reads(screen, library)
    _group_by_clone(screen)
    _run(screen, qtbot)
    assert screen.shown_sections() == ["Clone-level verification"]
    for title in ("Read alignment map", "Individual reads", "Combined coverage"):
        assert title in screen._sections
    assert screen.tracks_figure.drawing(screen.tracks_figure.svg()).startswith("<svg")
    assert [
        screen.read_result_table.row_at(i) for i in range(screen.read_result_table.row_count())
    ] == read_alignment_rows(screen.alignments, screen.result["clones"])
    assert screen.coverage_metrics.pairs() == coverage_metrics(screen.depth, len(screen.alignments))


def test_a_clone_can_be_inspected(screen, library, qtbot):
    _add_reads(screen, library)
    _group_by_clone(screen)
    _run(screen, qtbot)
    screen.clone_box.setCurrentIndex(screen.clone_box.findData("clone02"))
    clone = screen.selected_clone()
    assert clone["Clone"] == "clone02"
    assert dict(screen.clone_metrics.pairs())["Result"] == clone["Result"]
    assert [
        screen.conflict_table.row_at(i) for i in range(screen.conflict_table.row_count())
    ] == conflict_rows(clone.get("_conflicts", []))


def test_the_four_reports_are_produced(screen, library, qtbot):
    from cloneone.legacy.report_tools import clone_results_csv

    _add_reads(screen, library)
    _group_by_clone(screen)
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save clone summary as CSV to library").click()
    assert saved[-1].data.decode() == clone_results_csv(screen.clone_results)
    screen.save_button("Save verification report as PDF to library").click()
    assert saved[-1].data[:4] == b"%PDF"
    screen.save_button("Save project JSON to library").click()
    assert b'"tool": "CloneOne"' in saved[-1].data
    screen.save_button("Save complete project package (.zip) to library").click()
    assert saved[-1].data[:2] == b"PK"


def test_whole_plasmid_confirmation_compares_the_sequenced_vector(
    screen, library, write_genbank, qtbot
):
    from cloneone.desktop.item_reader import read_item

    # The sequenced vector is the expected construct with one base changed.
    sequenced = CONSTRUCT[:300] + ("A" if CONSTRUCT[300] != "A" else "C") + CONSTRUCT[301:]
    write_genbank(library.root / "P/Verify/sequenced.gb", sequenced, topology="circular")
    library.scan()
    record = library.index.by_path("P/Verify/sequenced.gb")
    screen.mode_box.setCurrentIndex(screen.mode_box.findData(VERIFICATION_MODES[2]))
    assert not screen.run_bar.button.isEnabled()
    assert "sequenced vector" in screen.run_bar.status_label.text()

    screen.assembly = read_item(library.root / record.rel_path).documents[0]
    screen.assembly_item_id = record.item_id
    screen._refresh_ready()
    assert screen.run_bar.button.isEnabled()
    _run(screen, qtbot)

    comparison = screen.result["comparison"]
    assert comparison.substitutions == 1
    assert screen.notice.level() == "warning"
    assert [
        screen.variant_table.row_at(i) for i in range(screen.variant_table.row_count())
    ] == variant_rows(comparison.variants)
    assert screen.region_table.row_count() > 0
    assert screen.shown_sections() == ["Backbone → GOI → whole-vector confirmation"]


def test_raw_fastq_says_why_it_is_secondary(screen):
    screen.mode_box.setCurrentIndex(screen.mode_box.findData(VERIFICATION_MODES[3]))
    assert not screen.run_bar.button.isEnabled()
    assert "intentionally secondary" in screen.run_bar.status_label.text()
    assert "Sanger FASTA alignment" in screen.mode_note.text()
