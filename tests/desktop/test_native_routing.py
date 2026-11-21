"""A converted tool opens natively; the rest still open through the engine."""

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.tool_catalog import entry_for_route
from cloneone.desktop.tools.orf_finder import OrfFinderScreen
from cloneone.desktop.tools.registry import native_screen_for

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
INSERTS = "Sequence Library/P/Inserts"


@pytest.fixture
def window(qtbot, library, write_genbank):
    project = library.create_project("P")
    library.create_folder(project, "Inserts")
    write_genbank(library.root / INSERTS / "KanR.gb", KANR)
    library.scan()
    record = library.index.by_path(f"{INSERTS}/KanR.gb")
    w = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(w)
    w.show()
    w.open_item(record.item_id)
    yield w, record
    w._quit_confirmed = True
    w.close()


def test_the_registry_knows_which_tools_are_native():
    from cloneone.desktop.tools.complement_reverse import ComplementReverseScreen
    from cloneone.desktop.tools.translate import TranslateScreen

    assert native_screen_for("orf-finder") is OrfFinderScreen
    assert native_screen_for("dna-translation") is TranslateScreen
    assert native_screen_for("reverse-complement") is ComplementReverseScreen
    from cloneone.desktop.tools.protein_analysis import ProteinAnalysisScreen

    assert native_screen_for("protein-analysis") is ProteinAnalysisScreen
    from cloneone.desktop.tools.design_primers import DesignPrimersScreen

    assert native_screen_for("primer-design") is DesignPrimersScreen
    # Every tool that is built is converted; none is left on the engine. A
    # place kept for a tool that is not built yet has no screen by design.
    from cloneone.desktop.tool_catalog import ready_entries

    unconverted = [
        entry.route for entry in ready_entries() if native_screen_for(entry.route) is None
    ]
    assert unconverted == []


def test_each_converted_tool_opens_natively_from_the_toolbar(window):
    w, record = window
    for route in ("orf-finder", "dna-translation", "reverse-complement"):
        w.open_tool(entry_for_route(route))
        screen = w.tool_pane.native_screen()
        assert screen is not None and screen.route == route
        # A tool opens empty, whatever the repository has selected.
        assert screen.item_id is None
        screen.set_item(record.item_id)
        assert screen.item_id == record.item_id


def test_opening_orf_finder_shows_a_native_screen_and_no_web_view(window, qtbot):
    w, record = window
    w.open_tool(entry_for_route("orf-finder"))
    screen = w.tool_pane.native_screen()
    assert isinstance(screen, OrfFinderScreen)
    assert screen.item_id is None
    assert "No item chosen" in screen.item_label.text()
    screen.set_item(record.item_id)
    assert screen.item_id == record.item_id
    assert w.tool_pane.title_label.text() == "ORF Finder"


def test_every_tool_opens_natively(window, qtbot):
    """Every tool is a Mac screen; the window has no engine and no web view."""

    w, _record = window
    assert not hasattr(w, "engine")
    assert not hasattr(w.tool_pane, "engine")
    from cloneone.desktop.tool_catalog import all_entries

    for entry in all_entries():
        w.open_tool(entry)
        if entry.ready:
            assert w.tool_pane.native_screen() is not None, entry.route
        else:
            # Its place is kept in the toolbar and it says so when opened.
            assert w.tool_pane.native_screen() is None, entry.route
            assert "not built yet" in w.tool_pane.error_label.text()


def test_reopening_a_tool_leaves_what_is_loaded_in_it_alone(window, library, write_genbank):
    """Coming back to a tool finds the work as it was left."""

    w, record = window
    w.open_tool(entry_for_route("orf-finder"))
    screen = w.tool_pane.native_screen()
    screen.set_item(record.item_id)
    write_genbank(library.root / INSERTS / "other.gb", KANR[:300])
    library.scan()
    other = library.index.by_path(f"{INSERTS}/other.gb")
    w.open_item(other.item_id)  # another sequence, opened and selected
    w.open_tool(entry_for_route("orf-finder"))
    assert w.tool_pane.native_screen() is screen
    assert screen.item_id == record.item_id


def test_saving_from_a_native_screen_reaches_the_library_with_its_link(window, library, qtbot):
    w, record = window
    w.open_tool(entry_for_route("orf-finder"))
    screen = w.tool_pane.native_screen()
    screen.set_item(record.item_id)
    with qtbot.waitSignal(screen.runFinished, timeout=30000):
        screen.run_bar.button.click()
    before = {item.item_id for item in library.index.all_items()}
    screen.save_button("Save ORF candidates as CSV to library").click()
    qtbot.waitUntil(lambda: getattr(w, "active_dialog", None) is not None, timeout=5000)
    sheet = w.active_dialog
    assert sheet.name_field.text() == f"{screen.document.name}_orf_candidates"
    sheet.save_button.click()
    new = [item for item in library.index.all_items() if item.item_id not in before]
    assert [item.name for item in new] == [f"{screen.document.name}_orf_candidates"]
    saved = new[0]
    assert saved.type_label == "Table"
    assert [link.to_id for link in library.index.links_for(saved.item_id)] == [record.item_id]
    assert library.index.history_for(saved.item_id)[0].text == "Made by ORF Finder"
    assert bridge.list_pending(library.root) == []


def test_choose_another_item_opens_the_picker_and_loads_the_choice(
    window, library, write_genbank, qtbot
):
    w, _record = window
    w.open_tool(entry_for_route("orf-finder"))
    screen = w.tool_pane.native_screen()
    write_genbank(library.root / INSERTS / "second.gb", KANR[:300])
    library.scan()
    second = library.index.by_path(f"{INSERTS}/second.gb")
    screen.change_item_button.click()
    dialog = w.tool_pane._item_dialog
    qtbot.addWidget(dialog)
    row = next(
        index
        for index in range(dialog.list.count())
        if dialog.list.item(index).text().startswith("second")
    )
    dialog.list.setCurrentRow(row)
    dialog.accept()
    assert screen.item_id == second.item_id
    assert "second" in screen.item_label.text()


def test_every_native_tool_opens_with_only_its_main_results(window, qtbot, library):
    """One format across the tools: the main result is shown, the rest are ticks."""
    from cloneone.desktop.tools.registry import native_routes

    w, record = window
    prepare = {
        "reverse-complement": lambda s: list(s.operation_checks.values())[2].setChecked(True),
    }
    for route in native_routes():
        if route == "protein-analysis":
            continue  # needs a protein item; covered in its own tests
        w.open_item(record.item_id)
        w.open_tool(entry_for_route(route))
        screen = w.tool_pane.native_screen()
        if route in prepare:
            prepare[route](screen)
        if screen.run_bar.button.isEnabled():
            with qtbot.waitSignal(screen.runFinished, timeout=60000):
                screen.run_bar.button.click()
        # A reading screen, such as a guide, has no Run: it is already showing.
        ticks = {title: tick.isChecked() for title, tick in screen._sections.items()}
        if not ticks:
            continue
        assert any(ticks.values()), f"{route}: nothing is shown"
        assert not all(ticks.values()) or len(ticks) == 1, f"{route}: everything is shown at once"
        assert screen.sections_bar.isVisibleTo(screen), route


def test_a_tool_keeps_the_sequence_it_was_given(window, library, write_genbank):
    """A tool is its own piece of work: the library's selection cannot move it.

    The sequence a tool runs on is loaded in the tool, and stays until another
    is loaded there, however the repository's selection changes meanwhile.
    """

    w, record = window
    w.open_tool(entry_for_route("plasmid-map"))
    screen = w.tool_pane.native_screen()
    assert screen.item_id is None  # a tool opens empty
    screen.set_item(record.item_id)
    assert screen.change_item_button.isVisibleTo(screen)
    assert screen.change_item_button.text() == "Load from library…"

    write_genbank(library.root / INSERTS / "other.gb", KANR[:300])
    library.scan()
    other = library.index.by_path(f"{INSERTS}/other.gb")
    w.show_item(other.item_id)
    assert screen.item_id == record.item_id
    # Loading it in the tool is what changes what the tool works on.
    screen.set_item(other.item_id)
    assert screen.item_id == other.item_id
    assert other.name in screen.item_label.text()


def test_a_reading_screen_loads_nothing_at_all(window, library, write_genbank):
    """A guide works on no item, so it offers no way to load one."""

    w, _record = window
    w.open_tool(entry_for_route("guide-cloning-strategy"))
    screen = w.tool_pane.native_screen()
    shown = screen.article.article_id
    assert not screen.change_item_button.isVisibleTo(screen)
    write_genbank(library.root / INSERTS / "another.gb", KANR[:300])
    library.scan()
    other = library.index.by_path(f"{INSERTS}/another.gb")
    w.show_item(other.item_id)
    assert screen.article.article_id == shown


def test_a_cloning_strategy_chosen_in_the_menu_reaches_the_screen(window):
    w, _record = window
    w.open_tool(entry_for_route("cds-expression-cloning"), "Golden Gate")
    screen = w.tool_pane.native_screen()
    assert screen.preferred_method == "Golden Gate"
