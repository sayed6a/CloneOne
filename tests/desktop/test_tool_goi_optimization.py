"""GOI Optimization as a native screen, against the workbench page."""

from pathlib import Path

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.goi_optimization import GoiOptimizationScreen
from cloneone.legacy.expression_architecture import DONOR_GROUPS
from cloneone.services.expression import (
    C_TAG_STOP_WARNING,
    CODON_STRATEGY_LABELS,
    DEFAULT_AVOID_SITES,
    FINAL_STOP_CHOICES,
    START_CODON_ACTIONS,
    buffer_guidance_rows,
    codon_strategy_for,
    expression_risk_rows,
    optimization_metric_rows,
    protein_property_metrics,
    run_expression_design,
)
from cloneone.services.expression_preflight import inspect_expression_input

ROOT = Path(__file__).resolve().parents[2]
TOKEN = "desktop-test-token"

KANR = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTGAAACAT"
    "GGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCGACCATC"
    "AAGCATTTTATCCGTACTCCTGATGATGCATGGTTACTCACCACTGCGATCCCCGGTAAAACAGCATTCCAGGTATTAGAAGAA"
    "TATCCTGATTCAGGTGAAAATATTGTTGATGCGCTGGCAGTGTTCCTGCGCCGGTTGCATTCGATTCCTGTTTGTAATTGTCCT"
    "TTTAACAGCGATCGCGTATTTCGTCTCGCTCAGGCGCAATCACGAATGAATAACGGTTTGGTTGATGCGAGTGATTTTGATGAC"
    "GAGCGTAATGGTTGGCCTGTTGAACAAGTCTGGAAAGAAATGCATAAGTTTTTGCCATTCTCACCGGATTCAGTCGTCACTCAT"
    "GGTGATTTCTCACTTGATAACCTTATTTTTGACGAGGGGAAATTAATAGGTTGTATTGATGTTGGACGAGTCGGAATCGCAGAC"
    "CGATACCAGGATCTTGCCATCCTATGGAACTGCCTCGGTGAGTTTTCTCCTTCATTACAGAAACGGCTTTTTCAAAAATATGGT"
    "ATTGATAATCCTGATATGAATAAATTGCAGTTTCATTTGATGCTCGATGAGTTTTTCTAA"
)


@pytest.fixture(autouse=True)
def desktop_env(library, monkeypatch):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


@pytest.fixture
def goi_item(library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "GOI")
    write_genbank(
        library.root / folder / "KanR.gb",
        KANR,
        features=(("CDS", 0, len(KANR), 1, "KanR"),),
    )
    library.scan()
    return library.index.by_path(f"{folder}/KanR.gb")


@pytest.fixture
def screen(qtbot, library, goi_item):
    widget = GoiOptimizationScreen(library, item_id=goi_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _run(widget, qtbot):
    with qtbot.waitSignal(widget.runFinished, timeout=120000):
        widget.run_bar.button.click()


def test_the_choices_are_the_services_choices(screen):
    donors = [screen.donor_box.itemText(i) for i in range(screen.donor_box.count())]
    assert donors == list(DONOR_GROUPS)
    starts = [screen.start_box.itemText(i) for i in range(screen.start_box.count())]
    assert starts == list(START_CODON_ACTIONS)
    strategies = [screen.strategy_box.itemText(i) for i in range(screen.strategy_box.count())]
    assert strategies == list(CODON_STRATEGY_LABELS)
    stops = [screen.final_stop_box.itemText(i) for i in range(screen.final_stop_box.count())]
    assert stops == list(FINAL_STOP_CHOICES)
    assert set(screen.avoid_sites()) == set(DEFAULT_AVOID_SITES)
    assert screen.strategy_box.currentData() == "Balanced optimization"


def test_the_opened_cds_is_read_and_named(screen):
    assert screen.goi_name() == "KanR"
    assert len(screen.sequence()) == len(KANR)
    assert "already begins with ATG" in screen.start_note.text()
    assert screen.remove_stop_check.isEnabled()  # KanR ends in TAA
    assert screen.transition_label.text()
    assert screen.blockers() == []
    assert screen.run_bar.button.isEnabled()


def test_a_cds_needs_a_name(screen):
    screen.goi_name_field.clear()
    assert any("gene name" in text for text in screen.blockers())
    assert not screen.run_bar.button.isEnabled()


def test_a_sequence_that_is_not_a_cds_is_refused(qtbot, library, write_genbank, desktop_env):
    project = library.create_project("Q")
    folder = library.create_folder(project, "GOI")
    write_genbank(library.root / folder / "partial.gb", "ATGAAAC")  # not a multiple of three
    library.scan()
    record = library.index.by_path(f"{folder}/partial.gb")
    widget = GoiOptimizationScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert any("divisible by 3" in text for text in widget.blockers())
    assert not widget.run_bar.button.isEnabled()


def test_a_c_terminal_tag_needs_the_stop_removed(screen):
    if screen.c_list.count() == 0:
        pytest.skip("this host offers no C-terminal component")
    screen.c_list.set_selected([screen.c_list.choices()[0]])
    screen._follow_components()
    assert C_TAG_STOP_WARNING in screen.blockers()
    assert screen.component_notice.level() == "warning"
    screen.remove_stop_check.setChecked(True)
    assert C_TAG_STOP_WARNING not in screen.blockers()


def test_strong_optimization_says_so_before_it_runs(screen):
    screen.strategy_box.setCurrentIndex(screen.strategy_box.findData("Strong optimization"))
    assert screen.strategy_notice.level() == "warning"
    assert "largest synonymous change set" in screen.strategy_notice.text()
    assert screen.read_settings().codon_strategy == codon_strategy_for("Strong optimization")


def test_the_preflight_is_the_services_preflight(screen):
    preflight = screen.run_preflight()
    expected = inspect_expression_input(
        KANR,
        donor_group=screen.donor_group(),
        recipient=screen.host_selector.recipient(),
        source_record=screen.source_record,
    )
    assert preflight["blockers"] == expected["blockers"]
    assert preflight["scope"] == expected["scope"]


def test_optimizing_gives_the_services_design(screen, qtbot):
    settings = screen.read_settings()
    _run(screen, qtbot)
    expected = run_expression_design(settings)
    assert screen.result.optimization.optimized == expected.optimization.optimized
    assert screen.result.optimization.protein_unchanged
    assert screen.metrics.pairs() == protein_property_metrics(screen.result.assessment)
    assert [
        screen.risk_table.row_at(index) for index in range(screen.risk_table.row_count())
    ] == expression_risk_rows(screen.result.assessment)
    assert [
        screen.buffer_table.row_at(index) for index in range(screen.buffer_table.row_count())
    ] == buffer_guidance_rows(screen.result.buffer_guidance)
    assert [
        screen.optimization_table.row_at(index)
        for index in range(screen.optimization_table.row_count())
    ] == optimization_metric_rows(screen.result.design, screen.result.optimization)


def test_the_screen_opens_on_the_final_sequence_only(screen, qtbot):
    _run(screen, qtbot)
    assert screen.shown_sections() == ["Final coding sequence"]
    assert "Modification log" in screen._sections
    assert "Purification guide" in screen._sections
    assert screen.optimized_box.text() == screen.result.optimization.optimized


def test_the_exports_are_the_optimized_goi_and_its_report(screen, qtbot):
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save optimized GOI as FASTA to library").click()
    assert saved[-1].data.decode().splitlines()[1] == screen.result.optimization.optimized
    assert saved[-1].file_name == "KanR_optimize_goi.fasta"
    screen.save_button("Save GOI expression report (.zip) to library").click()
    assert saved[-1].data[:2] == b"PK"  # a zip archive
    assert saved[-1].file_name == "KanR_expression_report.zip"


def test_an_rna_gene_is_sent_to_the_other_workflow(qtbot, library, write_genbank, desktop_env):
    """GOI Optimization does not optimize functional RNA; it says so."""

    trna = "GGGCGTGTGGCGTAGTCGGTAGCGCGCTCCCTTAGCATGGGAGAGGTCTCCGGTTCGATTCCGGACTCGTCCA"
    project = library.create_project("R")
    folder = library.create_folder(project, "RNA")
    write_genbank(
        library.root / folder / "trna.gb", trna, features=(("tRNA", 0, len(trna), 1, "tRNA-Ala"),)
    )
    library.scan()
    record = library.index.by_path(f"{folder}/trna.gb")
    widget = GoiOptimizationScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert widget.is_rna_like()
    assert "RNA Expression Cloning" in widget.notice.text()


def test_both_screens_optimize_the_same_gene(library, goi_item, qtbot):
    """The same CDS and the same settings, in the workbench and on the Mac screen."""

    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(ROOT / "tests" / "desktop_engine_app.py"), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "cds-expression-cloning"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = goi_item.item_id
    app.session_state["expr_cds"] = KANR
    app.session_state["expr_goi_name_v293"] = "KanR"
    app.run()
    assert not app.exception
    # The page recomputes the suggested gene name from the sequence, so the
    # name is typed into its field rather than pre-seeded in session state.
    app.text_input(key="expr_goi_name_v293").set_value("KanR").run()
    app.button(key="run_expression_v210").click().run()
    assert not app.exception
    assert not [error.value for error in app.error]
    web_design = app.session_state["expr_design_v22"]
    web_opt = app.session_state["expr_opt_v22"]
    web_assess = app.session_state["expr_assess_v22"]

    screen = GoiOptimizationScreen(library, item_id=goi_item.item_id)
    qtbot.addWidget(screen)
    hosts = screen.host_selector.host_box
    hosts.setCurrentIndex(hosts.findText(app.session_state["expr_host_selected_v22"]))
    _run(screen, qtbot)

    assert screen.result.optimization.optimized == web_opt.optimized
    assert screen.result.design.preoptimization_cds == web_design.preoptimization_cds
    assert protein_property_metrics(screen.result.assessment) == protein_property_metrics(
        web_assess
    )
    assert expression_risk_rows(screen.result.assessment) == expression_risk_rows(web_assess)
    assert optimization_metric_rows(
        screen.result.design, screen.result.optimization
    ) == optimization_metric_rows(web_design, web_opt)


def test_the_optimized_gene_is_handed_to_the_cloning_tool(screen, qtbot):
    """Optimization ends by passing the gene on; cloning is a separate tool."""

    _run(screen, qtbot)
    handed = []
    screen.handoffRequested.connect(lambda route, payload: handed.append((route, payload)))
    screen.handoff_button.click()
    route, payload = handed[0]
    assert route == "cds-expression-cloning"
    assert payload["document"].sequence == screen.result.optimization.optimized
    assert payload["input_ids"] == screen.input_ids()
    # The optimization screen itself does no cloning.
    assert not hasattr(screen, "cloning_panel")


# -- how the lists are chosen from, and removing the start codon -----------


def test_the_lists_are_chosen_from_a_drop_down(screen):
    """Sites to avoid and the fusion components are picked as a strategy is."""

    from cloneone.desktop.tools.widgets import CheckCombo, CheckList
    from cloneone.services.expression import DEFAULT_AVOID_SITES

    assert isinstance(screen.avoid_list, CheckList)
    for widget in (screen.n_list, screen.c_list):
        assert isinstance(widget, CheckCombo)
    assert set(screen.avoid_sites()) == set(DEFAULT_AVOID_SITES)
    # The line says what has been taken, so nothing has to be scrolled to.
    for site in DEFAULT_AVOID_SITES:
        assert site in screen.avoid_list.text()
    screen.avoid_list.set_selected([])
    assert screen.avoid_sites() == []
    assert screen.avoid_list.text() == "No site avoided"


def test_the_sites_to_avoid_are_the_cloning_tools_enzymes(screen):
    """A site avoided while the gene is designed is one it can be cloned at."""

    from cloneone.legacy.enzyme_data import TYPE_IIS, conventional_site_addition_names
    from cloneone.services.expression import avoidable_enzymes

    offered = screen.avoid_list.choices()
    assert offered == avoidable_enzymes()
    assert set(conventional_site_addition_names()) <= set(offered)
    assert set(TYPE_IIS) <= set(offered)
    assert len(offered) > 250


def test_a_long_list_can_be_searched(screen):
    """Hundreds of enzymes: the find field narrows them to what is typed."""

    combo = screen.avoid_list.combo
    screen.avoid_list.find.setText("ncoi")
    shown = [
        combo.choices()[row] for row in range(combo.count()) if not combo.view().isRowHidden(row)
    ]
    assert shown == ["NcoI"]
    # Finding something does not untick anything.
    assert "NcoI" in screen.avoid_sites()
    screen.avoid_list.find.clear()
    assert not combo.view().isRowHidden(0)


def test_ticking_a_site_keeps_the_list_open(screen, qtbot):
    """Several sites are ticked in one visit: a tick does not close the list."""

    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    combo = screen.avoid_list.combo
    combo.set_selected([])
    combo.showPopup()
    view = combo.view()
    for row in (0, 1):
        rect = view.visualRect(combo._model.index(row, 0))
        event = QMouseEvent(
            QEvent.Type.MouseButtonRelease,
            QPointF(rect.center()),
            QPointF(rect.center()),
            Qt.MouseButton.LeftButton,
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
        )
        assert combo.eventFilter(view.viewport(), event) is True
    assert combo.selected() == combo.choices()[:2]
    combo.hidePopup()  # the list closes when it is asked to


def test_the_start_codon_can_be_removed(screen, qtbot):
    """The GOI gives up its own ATG when the construct supplies one."""

    from cloneone.services.expression import START_REMOVED_NOTE, start_codon_engine_value

    assert "Remove start codon" in [
        screen.start_box.itemText(index) for index in range(screen.start_box.count())
    ]
    screen.start_box.setCurrentIndex(screen.start_box.findData("Remove start codon"))
    assert screen.start_note.text() == START_REMOVED_NOTE
    assert screen.read_settings().start_codon_action == start_codon_engine_value(
        "Remove start codon"
    )
    with qtbot.waitSignal(screen.runFinished, timeout=120000):
        screen.run_bar.button.click()
    design = screen.result.design
    # The gene goes in without an initiator of its own, and is told so.
    assert screen.result.optimization.optimized[:3] != "ATG"
    assert any("Start codon removed" in str(note) for note in design.warnings)
    assert any(
        change.get("category") == "start_codon" and change.get("final") == ""
        for change in design.design_changes
    )
