"""Design and Generate Plasmid/Vector as a native screen, against the web page."""

from pathlib import Path

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.plasmid_design import PlasmidDesignScreen
from cloneone.core.contracts import FindingSeverity
from cloneone.services.plasmid_design import (
    ASSEMBLY_METHODS,
    DESIGN_PURPOSES,
    HOST_CATEGORIES,
    assemble_plasmid,
    compatible_vector_types,
    design_fasta,
    design_issue_rows,
    design_json,
    design_metrics,
    detected_module_rows,
    source_manifest_rows,
)
from cloneone.services.plasmid_mapping import feature_table_csv, genbank_export

ROOT = Path(__file__).resolve().parents[2]
TOKEN = "desktop-test-token"

ORI = "ATGCGGCCTTTAAGGCCAATTCCGGAATTCC"
MARKER = "ATGAAACGTTTAGCGGATCCGGAATTCTAA"
PROMOTER = "TTGACAATTAATCATCGGCTCGTATAATGTGTGGA"
MCS = "GAATTCGGATCCAAGCTTCTCGAGCTGCAG"
TERM = "AAAAAAGCCCGCTCATTAGGCGGGCTTTTTT"
LINKER = "GGTGGCGGTTCTGGCGGAGGT"
FILLER = "ACGT" * 40
# A backbone with every module an expression plasmid is checked for.
BACKBONE = ORI + FILLER + MARKER + FILLER + PROMOTER + MCS + LINKER + TERM + FILLER
BACKBONE_FEATURES = (
    ("rep_origin", 0, len(ORI), 1, "ColE1 ori"),
    ("CDS", len(ORI) + len(FILLER), len(ORI) + len(FILLER) + len(MARKER), 1, "AmpR marker"),
    (
        "promoter",
        len(ORI) + 2 * len(FILLER) + len(MARKER),
        len(ORI) + 2 * len(FILLER) + len(MARKER) + len(PROMOTER),
        1,
        "lac promoter",
    ),
    (
        "misc_feature",
        len(ORI) + 2 * len(FILLER) + len(MARKER) + len(PROMOTER),
        len(ORI) + 2 * len(FILLER) + len(MARKER) + len(PROMOTER) + len(MCS),
        1,
        "MCS",
    ),
    (
        "misc_feature",
        len(ORI) + 2 * len(FILLER) + len(MARKER) + len(PROMOTER) + len(MCS),
        len(ORI) + 2 * len(FILLER) + len(MARKER) + len(PROMOTER) + len(MCS) + len(LINKER),
        1,
        "assembly linker",
    ),
    (
        "terminator",
        len(ORI) + 2 * len(FILLER) + len(MARKER) + len(PROMOTER) + len(MCS) + len(LINKER),
        len(BACKBONE) - len(FILLER),
        1,
        "rrnB terminator",
    ),
)
PARTS_RECORD = "ATGC" * 30
PARTS_FEATURES = (("promoter", 10, 45, 1, "T7 promoter"),)


@pytest.fixture(autouse=True)
def desktop_env(library, monkeypatch):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


@pytest.fixture
def backbone_item(library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "Vectors")
    write_genbank(
        library.root / folder / "pBackbone.gb",
        BACKBONE,
        topology="circular",
        features=BACKBONE_FEATURES,
    )
    write_genbank(library.root / folder / "parts.gb", PARTS_RECORD, features=PARTS_FEATURES)
    library.scan()
    return library.index.by_path(f"{folder}/pBackbone.gb")


@pytest.fixture
def screen(qtbot, library, backbone_item):
    widget = PlasmidDesignScreen(library, item_id=backbone_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _supply_terminator(screen) -> None:
    """Nothing to supply: this backbone carries its own terminator.

    It is kept as a named step so that a backbone which does lack one can be
    put through the same tests by filling the editor here.
    """

    if screen.editors["goi_terminator"].isVisibleTo(screen.guided_group):
        screen.editors["goi_terminator"].set_sequence(TERM)


def _run(widget, qtbot):
    with qtbot.waitSignal(widget.runFinished, timeout=120000):
        widget.run_bar.button.click()


def test_the_choices_are_the_services_choices(screen):
    hosts = [screen.propagation_box.itemText(i) for i in range(screen.propagation_box.count())]
    assert hosts == list(HOST_CATEGORIES)
    purposes = [screen.purpose_box.itemText(i) for i in range(screen.purpose_box.count())]
    assert purposes == list(DESIGN_PURPOSES)
    methods = [screen.assembly_box.itemText(i) for i in range(screen.assembly_box.count())]
    assert methods == list(ASSEMBLY_METHODS)
    # The vector types follow the chosen expression host.
    screen.expression_box.setCurrentIndex(list(HOST_CATEGORIES).index("Yeast"))
    options = [screen.vector_box.itemText(i) for i in range(screen.vector_box.count())]
    assert options == list(compatible_vector_types("Yeast"))


def test_the_backbone_is_read_and_its_modules_detected(screen):
    assert screen.document is not None
    rows = [screen.sources_table.row_at(index) for index in range(screen.sources_table.row_count())]
    assert rows == source_manifest_rows(screen.source_documents(), screen.source_names())
    module_rows = [
        screen.modules_table.row_at(index) for index in range(screen.modules_table.row_count())
    ]
    assert module_rows == detected_module_rows(screen.modules)
    assert {row["Category"] for row in module_rows} >= {"origin", "marker", "promoter"}
    assert screen.name_field.text() == f"{screen.document.name}_design"
    # The backbone is opened at its own cloning site, not at the end of the
    # molecule: a cassette inserted past the terminator has no promoter in front
    # of it and nothing to end its transcript, which validation then refuses.
    mcs_start = len(ORI) + 2 * len(FILLER) + len(MARKER) + len(PROMOTER)
    assert screen.position_spin.value() == mcs_start
    assert "cloning site" in screen.position_note.text()


def test_a_backbone_without_a_cloning_site_opens_at_its_end(qtbot, library, write_genbank):
    """Nothing to insert between: the old default, and the note says why."""

    project = library.create_project("P")
    folder = library.create_folder(project, "Vectors")
    bare = ORI + FILLER + MARKER + FILLER
    write_genbank(
        library.root / folder / "bare.gb",
        bare,
        topology="circular",
        features=(
            ("rep_origin", 0, len(ORI), 1, "ColE1 ori"),
            ("CDS", len(ORI) + len(FILLER), len(ORI) + len(FILLER) + len(MARKER), 1, "AmpR"),
        ),
    )
    library.scan()
    record = library.index.by_path(f"{folder}/bare.gb")
    widget = PlasmidDesignScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)

    assert widget.position_spin.value() == widget.document.length
    assert "no cloning site" in widget.position_note.text()


def test_a_protein_item_cannot_start_a_design(qtbot, library, desktop_env):
    project = library.create_project("P")
    folder = library.create_folder(project, "Proteins")
    # Letters that are not nucleotide ambiguity codes, so this reads as protein.
    (library.root / folder / "p.faa").write_text(">p\nMLLQPWIRSEFYH\n", encoding="utf-8")
    library.scan()
    record = library.index.by_path(f"{folder}/p.faa")
    widget = PlasmidDesignScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "DNA backbone" in widget.run_bar.status_label.text()


def test_only_the_modules_the_backbone_lacks_are_asked_for(screen):
    """What the file already carries is not asked for again.

    This backbone is annotated with an origin, a marker, a promoter, an MCS,
    an assembly linker and an rrnB terminator, so the guided design asks for
    none of them and can run as it stands.
    """

    assert {module["category"] for module in screen.modules} >= {
        "origin",
        "marker",
        "promoter",
        "terminator",
    }
    for component in ("goi_promoter", "assembly_linker", "goi_terminator"):
        assert not screen.editors[component].isVisibleTo(screen.guided_group), component
    assert screen.blockers() == []
    assert screen.run_bar.button.isEnabled()


def test_the_screen_says_what_is_still_missing(qtbot, library, write_genbank, desktop_env):
    project = library.create_project("Q")
    folder = library.create_folder(project, "Vectors")
    write_genbank(library.root / folder / "bare.gb", "ACGT" * 200, topology="circular")
    library.scan()
    record = library.index.by_path(f"{folder}/bare.gb")
    widget = PlasmidDesignScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    blockers = widget.blockers()
    assert any("origin" in text for text in blockers)
    assert any("marker" in text for text in blockers)
    assert not widget.run_bar.button.isEnabled()
    assert widget.run_bar.status_label.text() == blockers[0]
    assert widget.guided_notes.isVisibleTo(widget.guided_group)


@pytest.fixture
def no_mcs_screen(qtbot, library, write_genbank, desktop_env):
    """A backbone with every module an expression plasmid needs except a cloning site."""

    project = library.create_project("Q")
    folder = library.create_folder(project, "Vectors")
    sequence = ORI + FILLER + MARKER + FILLER + PROMOTER + LINKER + TERM + FILLER
    after_marker = len(ORI) + 2 * len(FILLER) + len(MARKER)
    write_genbank(
        library.root / folder / "noMcs.gb",
        sequence,
        topology="circular",
        features=(
            ("rep_origin", 0, len(ORI), 1, "ColE1 ori"),
            ("CDS", len(ORI) + len(FILLER), len(ORI) + len(FILLER) + len(MARKER), 1, "AmpR"),
            ("promoter", after_marker, after_marker + len(PROMOTER), 1, "lac promoter"),
            (
                "misc_feature",
                after_marker + len(PROMOTER),
                after_marker + len(PROMOTER) + len(LINKER),
                1,
                "assembly linker",
            ),
            (
                "terminator",
                after_marker + len(PROMOTER) + len(LINKER),
                len(sequence) - len(FILLER),
                1,
                "rrnB terminator",
            ),
        ),
    )
    library.scan()
    record = library.index.by_path(f"{folder}/noMcs.gb")
    widget = PlasmidDesignScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    return widget


def test_gibson_and_golden_gate_do_not_ask_for_a_cloning_site(no_mcs_screen):
    """They make their own junctions, so a polylinker is not a requirement."""

    widget = no_mcs_screen
    assert widget.vector_type() == "Expression plasmid"
    for method in ("Gibson Assembly", "Golden Gate", "Other explicit assembly"):
        widget.assembly_box.setCurrentIndex(widget.assembly_box.findData(method))
        assert not widget.mcs_required(), method
        # Nothing to fill in, nothing blocking, and the note says why.
        assert not widget.mcs_row.isVisibleTo(widget.guided_group), method
        assert not any("MCS" in text for text in widget.blockers()), method
        assert method in widget.mcs_note.text()
        assert not widget.read_settings()["design_context"]["require_mcs"]
        # No cloning site is built into the construct unasked, either.
        components, _blockers, _context = widget.guided_components()
        assert not [c for c in components if c.category == "MCS/assembly"], method


def test_a_restriction_plan_still_asks_for_a_cloning_site(no_mcs_screen):
    widget = no_mcs_screen
    widget.assembly_box.setCurrentIndex(widget.assembly_box.findData("Restriction / MCS"))
    assert widget.mcs_required()
    assert widget.mcs_row.isVisibleTo(widget.guided_group)
    assert not widget.add_mcs_check.isVisibleTo(widget.guided_group)
    widget.mcs_list.clearSelection()
    assert any("MCS site" in text for text in widget.blockers())


def test_a_cloning_site_can_still_be_asked_for_with_gibson(no_mcs_screen):
    """Wanted for later cloning, it is ticked on rather than taken for granted."""

    widget = no_mcs_screen
    widget.assembly_box.setCurrentIndex(widget.assembly_box.findData("Gibson Assembly"))
    assert widget.add_mcs_check.isVisibleTo(widget.guided_group)
    widget.add_mcs_check.setChecked(True)
    assert widget.mcs_row.isVisibleTo(widget.guided_group)
    components, blockers, _context = widget.guided_components()
    assert blockers == []
    assert [c.name for c in components if c.category == "MCS/assembly"] == [
        "Multiple cloning site"
    ]


def test_several_cloning_sites_are_a_caution_not_a_blocker(no_mcs_screen, qtbot):
    """A backbone that already carries the chosen sites no longer stops the design.

    Every site the person picks is built into the new cloning site, so a
    backbone carrying any of them has that enzyme twice. That is worth saying
    and worth planning around; it is not a reason to withhold the design.
    """

    widget = no_mcs_screen
    widget.cargo_box.setCurrentIndex(widget.cargo_box.findData("Multiple cloning site"))
    assert len(widget.mcs_enzymes()) > 1
    _run(widget, qtbot)

    design = widget.result
    repeated = [issue for issue in design.issues if issue.code == "mcs-site-not-unique"]
    assert repeated, "this backbone shares sites with the chosen MCS"
    assert all(issue.severity is FindingSeverity.WARNING for issue in repeated)
    assert not design.has_errors
    # So the design is there to look at and to hand on.
    assert design.document.sequence
    assert all(button.isEnabled() for button in widget.handoff_buttons.values())


def test_a_t7_promoter_is_blocked_until_the_polymerase_is_confirmed(screen):
    _supply_terminator(screen)
    screen.promoter_system_box.setCurrentIndex(screen.promoter_system_box.findData("T7"))
    assert screen.t7_check.isVisibleTo(screen.guided_group)
    assert any("T7 RNA-polymerase" in text for text in screen.blockers())
    screen.t7_check.setChecked(True)
    assert screen.blockers() == []
    assert screen.read_settings()["design_context"]["t7_rna_polymerase_available"]


def test_the_method_settings_follow_the_assembly_method(screen):
    screen.assembly_box.setCurrentIndex(screen.assembly_box.findData("Gibson Assembly"))
    assert screen.overlap_spin.isVisibleTo(screen)
    assert not screen.type_iis_box.isVisibleTo(screen)
    assert screen.read_settings()["design_context"]["overlap_length"] == 25
    screen.assembly_box.setCurrentIndex(screen.assembly_box.findData("Golden Gate"))
    assert screen.type_iis_box.isVisibleTo(screen)
    assert "type_iis_enzyme" in screen.read_settings()["design_context"]
    assert "overlap_length" not in screen.read_settings()["design_context"]


def test_a_module_from_another_record_is_carried_in_as_a_component(screen, library):
    parts = library.index.by_path("Sequence Library/P/Vectors/parts.gb")
    from cloneone.desktop.item_reader import read_item

    document = read_item(library.root / parts.rel_path).documents[0]
    screen.extra_sources.append(document)
    screen.extra_names.append(parts.name)
    screen._read_modules()
    module = next(item for item in screen.modules if item["source_record_id"] == document.record_id)
    screen.module_choices.tick_for(module["module_id"]).setChecked(True)
    components = screen.imported_components()
    assert [component.name for component in components] == [module["label"]]
    assert screen.read_settings()["design_context"]["detected_module_count"] == 1


def test_assembling_gives_the_services_design(screen, qtbot):
    _supply_terminator(screen)
    settings = screen.read_settings()
    _run(screen, qtbot)
    expected = assemble_plasmid(
        settings["backbone"],
        design_name=settings["design_name"],
        host=settings["host"],
        vector_type=settings["vector_type"],
        insertion_position=int(settings["insertion_position"]),
        components=settings["components"],
        topology=settings["topology"],
        design_context=settings["design_context"],
    )
    assert screen.result.document.sequence == expected.document.sequence
    assert design_issue_rows(screen.result) == design_issue_rows(expected)
    assert screen.metrics.pairs() == design_metrics(screen.result)
    rows = [screen.issues_table.row_at(index) for index in range(screen.issues_table.row_count())]
    assert rows == design_issue_rows(screen.result)


def test_the_screen_opens_on_the_validation_only(screen, qtbot):
    _supply_terminator(screen)
    _run(screen, qtbot)
    assert screen.shown_sections() == ["Deterministic validation"]
    assert "Design map" in screen._sections
    assert "Design features" in screen._sections
    screen.section_tick("Design map").setChecked(True)
    assert screen.map_figure.svg().startswith("<svg")


def test_the_four_exports_are_the_service_exports(screen, qtbot):
    _supply_terminator(screen)
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    design = screen.result
    screen.save_button("Save design sequence as FASTA to library").click()
    assert saved[-1].data.decode() == design_fasta(design)
    screen.save_button("Save design audit as JSON to library").click()
    assert saved[-1].data.decode() == design_json(design)
    screen.save_button("Save feature table as CSV to library").click()
    assert saved[-1].data.decode() == feature_table_csv(design.features)
    screen.save_button("Save annotated design as GenBank to library").click()
    assert saved[-1].data.decode() == genbank_export(
        design.document,
        design.features,
        name=design.document.name,
        topology=design.document.topology,
    )
    assert all(
        output.file_name.endswith(("_DRAFT.gb", "_DRAFT.fasta", "_DRAFT.csv", "_DRAFT.json"))
        or "_DRAFT" in output.file_name
        for output in saved
    )


def test_a_hand_off_carries_the_design_itself(screen, qtbot):
    _supply_terminator(screen)
    _run(screen, qtbot)
    handed = []
    screen.handoffRequested.connect(lambda route, payload: handed.append((route, payload)))
    screen.handoff_buttons["plasmid-map"].click()
    route, payload = handed[0]
    assert route == "plasmid-map"
    # The design is not in the library yet, so it travels as the document itself.
    assert payload["document"].sequence == screen.result.document.sequence
    assert payload["input_ids"] == screen.input_ids()


def test_manual_mode_asks_for_every_component(screen):
    screen.mode_box.setCurrentIndex(screen.mode_box.findData("Manual assembly"))
    assert screen.manual_group.isVisibleTo(screen)
    assert not screen.guided_group.isVisibleTo(screen)
    assert any("needs a name and a DNA sequence" in text for text in screen.blockers())
    screen.manual_rows[0].editor.set_sequence("ATGAAATAG")
    screen.manual_rows[0].editor.name_field.setText("test CDS")
    screen.manual_rows[0].category_box.setCurrentIndex(
        screen.manual_rows[0].category_box.findData("CDS")
    )
    # The backbone's annotated terminator reads as a marker, so the gate still
    # asks for one; supply it as the second ordered component.
    screen.manual_count.setValue(2)
    screen.manual_rows[1].editor.set_sequence(TERM)
    screen.manual_rows[1].editor.name_field.setText("rrnB")
    screen.manual_rows[1].category_box.setCurrentIndex(
        screen.manual_rows[1].category_box.findData("terminator")
    )
    assert screen.blockers() == []
    components, _blockers = screen.manual_components()
    assert [component.name for component in components] == ["test CDS", "rrnB"]
    assert components[0].category == "CDS"


def test_an_unreadable_component_reports_the_services_message(screen):
    screen.mode_box.setCurrentIndex(screen.mode_box.findData("Manual assembly"))
    screen.manual_rows[0].editor.set_sequence(">a\nACGT\n>b\nACGT\n")
    assert any("one sequence record" in text for text in screen.blockers())


def test_both_screens_assemble_the_same_design(library, backbone_item, qtbot):
    """The same backbone and the same one supplied component, both ways."""

    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(ROOT / "tests" / "desktop_engine_app.py"), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "plasmid-design"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = backbone_item.item_id
    app.run()
    assert not app.exception
    app.button(key="design_plasmid_run_v2143").click().run()
    assert not app.exception
    web = app.session_state["design_plasmid_result_v2143"]

    screen = PlasmidDesignScreen(library, item_id=backbone_item.item_id)
    qtbot.addWidget(screen)
    _supply_terminator(screen)
    _run(screen, qtbot)

    assert screen.result.document.sequence == web.document.sequence
    assert screen.result.document.name == web.document.name
    assert design_issue_rows(screen.result) == design_issue_rows(web)
    assert design_metrics(screen.result) == design_metrics(web)
    assert design_fasta(screen.result) == design_fasta(web)
    assert feature_table_csv(screen.result.features) == feature_table_csv(web.features)


def test_the_hand_off_opens_the_other_tool_on_the_design_itself(qtbot, library, backbone_item):
    """A design has no library item yet, so the draft travels to the next tool."""

    from cloneone.desktop.lock import LockState
    from cloneone.desktop.main_window import MainWindow
    from cloneone.desktop.tool_catalog import entry_for_route

    window = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(window)
    window._quit_confirmed = True  # qtbot closes it; no quit confirmation is wanted
    window.open_tool(entry_for_route("plasmid-design"))
    screen = window.tool_pane.native_screen()
    screen.set_item(backbone_item.item_id)  # a tool opens empty and is loaded in
    _supply_terminator(screen)
    _run(screen, qtbot)
    design = screen.result

    screen.handoff_buttons["plasmid-map"].click()
    target = window.tool_pane.native_screen()
    assert target.route == "plasmid-map"
    assert target.document.sequence == design.document.sequence
    assert target.item_id is None
    # A result saved from there is still linked to the backbone it came from.
    assert target.input_ids() == [backbone_item.item_id]
    assert "not saved yet" in target.item_label.text()


def test_the_optional_tags_and_linkers_start_folded_away(screen):
    """The same three expanders the web page keeps closed."""

    assert not screen.n_terminal_section.is_open()
    assert not screen.c_terminal_section.is_open()
    assert not screen.spacer_section.is_open()
    assert not screen.editors["purification_tag"].isVisibleTo(screen.guided_group)
    screen.n_terminal_section.set_open(True)
    assert screen.editors["purification_tag"].isVisibleTo(screen.guided_group)
    # Folded away is not "left out": a filled optional component still counts.
    screen.editors["purification_tag"].set_sequence("CATCATCATCATCATCAT")
    _supply_terminator(screen)
    _, _blockers, _context = screen.guided_components()
    components, _blockers2, _context2 = screen.guided_components()
    assert "Purification tag" in [component.name for component in components]


def test_a_backbone_cds_is_reviewed_not_treated_as_unplaced_cargo(
    qtbot, library, write_genbank
):
    """lacI came with the vector; it is not this design's cargo.

    Every CDS annotated in the supplied backbone used to be required to carry a
    promoter, a linker and a terminator of its own, as if the design had placed
    it. No field in the guided interface could satisfy that, so a backbone with
    more than an origin and a marker could never produce an error-free design.
    """

    from cloneone.services.plasmid_design import FindingSeverity

    # A repressor with no promoter annotated in front of it, as pET-28a ships.
    repressor = "ATG" + "AAACGTGCGGATCCGGAAGTT" * 6 + "TAA"
    sequence = (
        ORI + FILLER + MARKER + FILLER + repressor + FILLER + PROMOTER + MCS + LINKER + TERM
    )
    at = len(ORI) + 2 * len(FILLER) + len(MARKER)
    project = library.create_project("P")
    folder = library.create_folder(project, "Vectors")
    write_genbank(
        library.root / folder / "repressor.gb",
        sequence,
        topology="circular",
        features=(
            ("rep_origin", 0, len(ORI), 1, "ColE1 ori"),
            ("CDS", len(ORI) + len(FILLER), len(ORI) + len(FILLER) + len(MARKER), 1, "AmpR"),
            ("CDS", at, at + len(repressor), 1, "lacI"),
            (
                "promoter",
                at + len(repressor) + len(FILLER),
                at + len(repressor) + len(FILLER) + len(PROMOTER),
                1,
                "lac promoter",
            ),
            (
                "misc_feature",
                at + len(repressor) + len(FILLER) + len(PROMOTER),
                at + len(repressor) + len(FILLER) + len(PROMOTER) + len(MCS),
                1,
                "MCS",
            ),
            (
                "misc_feature",
                len(sequence) - len(TERM) - len(LINKER),
                len(sequence) - len(TERM),
                1,
                "assembly linker",
            ),
            ("terminator", len(sequence) - len(TERM), len(sequence), 1, "terminator"),
        ),
    )
    library.scan()
    record = library.index.by_path(f"{folder}/repressor.gb")
    widget = PlasmidDesignScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    _supply_terminator(widget)

    assert widget.blockers() == []
    design = widget.run(widget.document, widget.read_settings())

    ordering = [issue for issue in design.issues if issue.code.startswith("expression-order-")]
    about_lacI = [issue for issue in ordering if "lacI" in issue.message]
    assert about_lacI, "the backbone's own CDS should still be reported for review"
    assert all(issue.severity is FindingSeverity.WARNING for issue in about_lacI)
    assert all("came with the supplied backbone" in issue.message for issue in about_lacI)
    # A backbone CDS needs no assembly linker: the design creates no junction at it.
    assert not [issue for issue in about_lacI if issue.code == "expression-order-linker"]
    assert not design.has_errors
