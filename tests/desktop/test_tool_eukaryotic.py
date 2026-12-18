"""The two eukaryotic review tools as native screens, against the web pages."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.eukaryotic_cassette import EukaryoticCassetteScreen
from cloneone.desktop.tools.protein_targeting import ProteinTargetingScreen
from cloneone.services.eukaryotic_analysis import (
    EUKARYOTIC_EXPRESSION_MODES,
    EUKARYOTIC_HOST_PROFILES,
    analyze_protein_targeting,
    cassette_check_rows,
    cassette_module_rows,
    eukaryotic_cassette_csv,
    protein_targeting_csv,
    targeting_finding_rows,
    validate_eukaryotic_cassette,
)

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
# One protein carrying every motif the transparent screen looks for.
PROTEIN = "MLLLLLLLLLLLLLLLLLLLLAAANNSTKKRRKKKDEL"
VECTOR = "ATGC" * 50
VECTOR_FEATURES = (
    ("promoter", 0, 10, 1, "CMV promoter"),
    ("CDS", 10, 30, 1, "GOI CDS"),
    ("polyA_signal", 30, 40, 1, "bGH polyA"),
    ("rep_origin", 40, 50, 1, "ColE1 ori"),
    ("CDS", 50, 70, 1, "AmpR marker"),
)


@pytest.fixture
def desktop_env(library, monkeypatch):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


@pytest.fixture
def protein_item(library, desktop_env):
    project = library.create_project("P")
    folder = library.create_folder(project, "Proteins")
    (library.root / folder / "secreted.faa").write_text(f">secreted\n{PROTEIN}\n", encoding="utf-8")
    library.scan()
    return library.index.by_path(f"{folder}/secreted.faa")


@pytest.fixture
def vector_item(library, write_genbank, desktop_env):
    project = library.create_project("P")
    folder = library.create_folder(project, "Vectors")
    write_genbank(
        library.root / folder / "cassette.gb",
        VECTOR,
        topology="circular",
        features=VECTOR_FEATURES,
    )
    library.scan()
    return library.index.by_path(f"{folder}/cassette.gb")


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=120000):
        screen.run_bar.button.click()


# -- Protein Targeting & Secretion Analysis --------------------------------


@pytest.fixture
def targeting(qtbot, library, protein_item):
    widget = ProteinTargetingScreen(library, item_id=protein_item.item_id)
    qtbot.addWidget(widget)
    return widget


def test_the_host_profiles_are_the_services_profiles(targeting):
    labels = [targeting.host_box.itemText(index) for index in range(targeting.host_box.count())]
    assert labels == list(EUKARYOTIC_HOST_PROFILES)
    chosen = EUKARYOTIC_HOST_PROFILES[targeting.host_profile()]
    assert targeting.profile_note.text() == chosen["description"]


def test_a_dna_item_cannot_be_screened_for_targeting(qtbot, library, write_genbank, desktop_env):
    project = library.create_project("D")
    folder = library.create_folder(project, "DNA")
    write_genbank(library.root / folder / "insert.gb", VECTOR)
    library.scan()
    record = library.index.by_path(f"{folder}/insert.gb")
    widget = ProteinTargetingScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "protein" in widget.run_bar.status_label.text()


def test_the_findings_are_the_services_findings(targeting, qtbot):
    _run(targeting, qtbot)
    expected = analyze_protein_targeting(targeting.document, host_profile=targeting.host_profile())
    rows = [
        targeting.findings_table.row_at(index)
        for index in range(targeting.findings_table.row_count())
    ]
    assert rows == targeting_finding_rows(expected)
    assert {row["Finding"] for row in rows} >= {
        "N-terminal hydrophobic region",
        "N-linked glycosylation sequon",
        "Basic-cluster/NLS-like motif",
        "ER-retention-like motif",
    }
    assert targeting.shown_sections() == ["Targeting findings"]
    assert dict(targeting.metrics.pairs())["Protein length"] == f"{len(PROTEIN):,} aa"


def test_the_targeting_csv_is_the_service_csv(targeting, qtbot):
    _run(targeting, qtbot)
    saved = []
    targeting.resultProduced.connect(lambda output, ids: saved.append(output))
    targeting.save_button("Save targeting analysis as CSV to library").click()
    assert saved[0].data.decode() == protein_targeting_csv(targeting.result)
    assert saved[0].file_name == "secreted_targeting_analysis.csv"
    assert PROTEIN not in saved[0].data.decode()


def test_both_targeting_screens_report_the_same_findings(library, protein_item, qtbot):
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "protein-targeting"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = protein_item.item_id
    app.run()
    assert not app.exception
    app.button(key="protein_targeting_run_v2190").click().run()
    assert not app.exception
    web = app.session_state["protein_targeting_result_v2190"]

    screen = ProteinTargetingScreen(library, item_id=protein_item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    assert targeting_finding_rows(screen.result) == targeting_finding_rows(web)
    assert protein_targeting_csv(screen.result) == protein_targeting_csv(web)


# -- Eukaryotic Expression Cassette Validator ------------------------------


@pytest.fixture
def cassette(qtbot, library, vector_item):
    widget = EukaryoticCassetteScreen(library, item_id=vector_item.item_id)
    qtbot.addWidget(widget)
    return widget


def test_bacterial_propagation_follows_the_expression_mode(cassette):
    modes = [cassette.mode_box.itemText(index) for index in range(cassette.mode_box.count())]
    assert modes == list(EUKARYOTIC_EXPRESSION_MODES)
    assert cassette.expression_mode() == "Transient expression plasmid"
    assert cassette.bacterial_check.isChecked()
    cassette.mode_box.setCurrentIndex(modes.index("Stable/integrating construct"))
    assert not cassette.bacterial_check.isChecked()
    cassette.bacterial_check.setChecked(True)  # the person may still ask for it
    assert cassette.read_settings()["require_bacterial_propagation"]


def test_the_checks_and_modules_are_the_services_rows(cassette, qtbot):
    _run(cassette, qtbot)
    expected = validate_eukaryotic_cassette(cassette.document, **cassette.read_settings())
    checks = [
        cassette.checks_table.row_at(index) for index in range(cassette.checks_table.row_count())
    ]
    modules = [
        cassette.modules_table.row_at(index) for index in range(cassette.modules_table.row_count())
    ]
    assert checks == cassette_check_rows(expected)
    assert modules == cassette_module_rows(expected)
    assert {row["Module"] for row in modules} >= {"CMV promoter", "bGH polyA"}
    # The checks open with the screen; the module list waits to be ticked on.
    assert cassette.shown_sections() == ["Validation checks"]
    assert dict(cassette.metrics.pairs())["Length"] == f"{len(VECTOR):,} bp"


def test_a_classical_mcs_is_never_required(cassette, qtbot):
    _run(cassette, qtbot)
    statuses = {
        row["Check"]: row["Status"]
        for row in (
            cassette.checks_table.row_at(index)
            for index in range(cassette.checks_table.row_count())
        )
    }
    assert statuses["Classical multiple-cloning site"] == "Optional"


def test_the_cassette_csv_is_the_service_csv(cassette, qtbot):
    _run(cassette, qtbot)
    saved = []
    cassette.resultProduced.connect(lambda output, ids: saved.append(output))
    cassette.save_button("Save cassette validation as CSV to library").click()
    assert saved[0].data.decode() == eukaryotic_cassette_csv(cassette.result)
    assert saved[0].file_name == "cassette_cassette_validation.csv"
    assert VECTOR not in saved[0].data.decode()


def test_both_cassette_screens_reach_the_same_verdict(library, vector_item, qtbot):
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "eukaryotic-cassette-validator"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = vector_item.item_id
    app.run()
    assert not app.exception
    app.button(key="eukaryotic_cassette_run_v2190").click().run()
    assert not app.exception
    web = app.session_state["eukaryotic_cassette_result_v2190"]

    screen = EukaryoticCassetteScreen(library, item_id=vector_item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    assert cassette_check_rows(screen.result) == cassette_check_rows(web)
    assert cassette_module_rows(screen.result) == cassette_module_rows(web)
    assert eukaryotic_cassette_csv(screen.result) == eukaryotic_cassette_csv(web)
