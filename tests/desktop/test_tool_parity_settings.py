"""Cross-interface parity where a *setting* is moved off its default.

All thirteen tools that exist in both the web application and the native Mac
application were already held to a cross-interface comparison before this file
was written -- ``test_tool_parity_orf.py``, ``test_tool_figures.py`` for
restriction sites and the plasmid map, ``test_tool_sequence_group.py`` for
translation and reverse-complement, and the per-tool files for the rest. Those
tests compare the two interfaces thoroughly, and this file does not repeat
them.

What they all hold fixed is the settings. Every existing comparison runs each
tool at its default: ``topology="circular"`` written into the fixture and never
varied, and genetic code 11 asserted rather than changed. So what is tested is
that the two interfaces agree when nothing is asked of them, and a setting that
reached the service from one interface but not the other would not be caught.

The gap is narrow but it is the part most likely to break, because a setting
has to travel through two entirely separate widget layers to reach the same
service call. These two tests move one setting each, and are built so that the
setting demonstrably changes the answer -- otherwise they would pass whether or
not it arrived.
"""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.restriction_sites import RestrictionSitesScreen
from cloneone.desktop.tools.translate import TranslateScreen
from cloneone.ui.sequence_input import INPUT_DOCS_KEY

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"

# A short KanR-like sequence with a clear ORF, so six-frame translation has
# something to find in every frame rather than a run of stops.
SEQUENCE = (
    "GAATTCATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGG"
    "TATAAATGGGCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTG"
    "TTTCTGAAACATGGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATG"
    "CCTCTTCCGACCATCAAGCATTTTATCCGTACTCCTGATGATGCATGGTTACTCACCACTGCGATCCCCGGTAAAACAGCA"
    "TTCCAGGTATTAGAAGAATATCCTGATTCAGGTGAAAATATTGTTGATGCGCTGGCAGTGTTCCTGCGCCGGTTGCATTCG"
    "ATTCCTGTTTGTAATTGTCCTTTTAACAGCGATCGCGTATTTCGTCTCGCTCAGGCGCAATCACGAATGAATAACGGTTTG"
    "GTTGATGCGAGTGATTTTGATGACGAGCGTAATGGTTGGCCTGTTGAACAAGTCTGGAAAGAAATGCATAAGTTTTTGCCA"
    "TTCTCACCGGATTCAGTCGTCACTCATGGTGATTTCTCACTTGATAACCTTATTTTTGACGAGGGGAAATTAATAGGTTGT"
    "ATTGATGTTGGACGAGTCGGAATCGCAGACCGATACCAGGATCTTGCCATCCTATGGAACTGCCTCGGTGAGTTTTCTCCT"
    "TCATTACAGAAACGGCTTTTTCAAAAATATGGTATTGATAATCCTGATATGAATAAATTGCAGTTTCATTTGATGCTCGAT"
    "GAGTTTTTCTAACTCGAGAAGCTT"
)

# EcoRI (GAATTC) exists only across the join: this ends GAAT and begins TC.
# Read linearly the enzyme is a non-cutter; read circularly it cuts once.
ORIGIN_SPANNING = "TC" + "A" * 60 + "GGATCC" + "A" * 60 + "GAAT"


def _item(library, write_genbank, monkeypatch, name, sequence):
    project = library.create_project(f"P{name}")
    folder = library.create_folder(project, name)
    write_genbank(library.root / folder / f"{name}.gb", sequence, topology="circular")
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    return library.index.by_path(f"{folder}/{name}.gb")


@pytest.fixture
def item(library, write_genbank, monkeypatch):
    return _item(library, write_genbank, monkeypatch, "Shared", SEQUENCE)


@pytest.fixture
def origin_item(library, write_genbank, monkeypatch):
    return _item(library, write_genbank, monkeypatch, "Origin", ORIGIN_SPANNING)


def _web_page(route: str, item_id: str, *, run_key: str | None = None) -> AppTest:
    """Open one tool's real web page on one library item, and run it."""
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = route
    app.query_params["token"] = TOKEN
    app.query_params["item"] = item_id
    app.run()
    assert not app.exception
    assert app.session_state[INPUT_DOCS_KEY], "the web page did not load the library item"
    if run_key is not None:
        app.button(key=run_key).click().run()
        assert not app.exception
    return app


def test_a_changed_genetic_code_reaches_the_service_from_both_interfaces(
    item, library, qtbot
):
    """Table 2, because tables 1 and 11 cannot tell these apart.

    Forcing the native screen to table 11 while the web used its own default
    left every assertion passing, which looked like a gap and is not one:
    tables 1 and 11 assign the same residue to all 64 codons and share their
    stop codons, differing only in which codons may initiate. Six-frame
    translation reports residues, so the two are indistinguishable here by
    construction.

    Table 2, the vertebrate mitochondrial code, genuinely differs -- AGA and
    AGG are stops, ATA is Met, TGA is Trp -- so selecting it on both sides
    makes the genetic-code setting part of the parity surface instead of a
    control that could be dropped unnoticed.
    """
    app = _web_page("dna-translation", item.item_id)
    app.selectbox(key="translate_genetic_code_v2183").set_value(2).run()
    assert not app.exception
    app.button(key="run_translate_v2183").click().run()
    assert not app.exception
    web_envelope = app.session_state["translate_result_v2139"]

    screen = TranslateScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    screen.code_box.setCurrentIndex(screen.code_box.findData(2))
    assert screen.read_settings() == 2
    with qtbot.waitSignal(screen.runFinished, timeout=30000):
        screen.run_bar.button.click()

    assert screen.result.results["six_frames"] == web_envelope.results["six_frames"]

    # Non-vacuous: table 2 must actually have produced a different protein from
    # the default, or this is comparing two identical defaults and would pass
    # even if neither interface forwarded the setting at all.
    default_web = _web_page(
        "dna-translation", item.item_id, run_key="run_translate_v2183"
    ).session_state["translate_result_v2139"]
    assert screen.result.results["six_frames"] != default_web.results["six_frames"], (
        "genetic code 2 produced the same six frames as the default, so this "
        "sequence cannot distinguish the codes and the comparison proves nothing"
    )


def test_both_interfaces_read_a_site_that_spans_the_origin(origin_item, library, qtbot):
    """The case where topology changes the answer rather than the label.

    ``ORIGIN_SPANNING`` carries EcoRI only across the join: it ends GAAT and
    begins TC. Read linearly the enzyme is a non-cutter; read circularly it
    cuts once. The existing restriction comparison in ``test_tool_figures.py``
    writes ``topology="circular"`` into its fixture but uses a sequence with no
    origin-spanning site, so it would agree whether or not either interface
    honoured the setting.
    """
    web = _web_page(
        "restriction-sites", origin_item.item_id, run_key="run_restriction_mapper_v2141"
    )
    web_envelope = web.session_state["restriction_mapper_result_v2141"]

    screen = RestrictionSitesScreen(library, item_id=origin_item.item_id)
    qtbot.addWidget(screen)
    with qtbot.waitSignal(screen.runFinished, timeout=30000):
        screen.run_bar.button.click()
    native_envelope = screen.result["envelope"]

    assert native_envelope.results["enzyme_rows"] == web_envelope.results["enzyme_rows"]
    assert native_envelope.results["counts"] == web_envelope.results["counts"]
    assert native_envelope.settings["topology"] == web_envelope.settings["topology"]

    by_enzyme = {row["enzyme"]: row for row in native_envelope.results["enzyme_rows"]}
    assert "EcoRI" in by_enzyme, (
        "EcoRI is missing from the enzyme rows entirely, so this test cannot "
        f"tell circular from linear reading. Rows present: {sorted(by_enzyme)}"
    )
    assert by_enzyme["EcoRI"]["count"] == 1, (
        "read circularly, the origin-spanning EcoRI site must be found; a count "
        "of 0 means the sequence was read linearly despite a circular topology"
    )
