"""The three Scientific Guides as native screens, against the web pages."""

from html import unescape
from pathlib import Path

import pytest
from PySide6.QtWidgets import QLabel
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.guides import (
    CITATIONS_SECTION,
    FACTS_SECTION,
    CloningStrategyGuideScreen,
    CrisprSystemGuideScreen,
    GenomeIntegrationGuideScreen,
)
from cloneone.services.scientific_guides import (
    CLONING,
    CRISPR,
    GUIDE_PAGE_DESCRIPTIONS,
    GUIDE_PAGE_NOTICE,
    GUIDE_READ_ONLY_NOTE,
    INTEGRATION,
    guide_catalog_caption,
    guide_catalog_manifest,
    guide_fact_rows,
    guide_list_sections,
    guide_support_status,
    search_guides,
)

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
GUIDES = {
    CLONING: (CloningStrategyGuideScreen, "guide-cloning-strategy", "cloning"),
    INTEGRATION: (GenomeIntegrationGuideScreen, "guide-genome-integration", "integration"),
    CRISPR: (CrisprSystemGuideScreen, "guide-crispr-systems", "crispr_system"),
}
LIST_HEADINGS = (
    "Components",
    "Workflow overview",
    "Use cases",
    "Advantages",
    "Limitations",
    "Validation",
)


@pytest.fixture(autouse=True)
def desktop_env(library, monkeypatch):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


@pytest.fixture
def cloning(qtbot, library):
    widget = CloningStrategyGuideScreen(library)
    qtbot.addWidget(widget)
    return widget


def _screen(qtbot, library, guide_type):
    widget = GUIDES[guide_type][0](library)
    qtbot.addWidget(widget)
    return widget


@pytest.mark.parametrize("guide_type", list(GUIDES))
def test_the_picker_lists_the_catalogs_strategies(qtbot, library, guide_type):
    screen = _screen(qtbot, library, guide_type)
    expected = [article.title for article in search_guides(guide_type=guide_type)]
    assert screen.strategy_titles() == expected
    assert len(expected) == guide_catalog_manifest()["guide_counts"][guide_type]
    assert screen.title == guide_type
    assert screen.description == GUIDE_PAGE_DESCRIPTIONS[guide_type]
    assert screen.catalog_note.text() == guide_catalog_caption(guide_type)


def test_a_guide_needs_no_sequence_and_offers_no_run(cloning):
    """A guide reads: it takes no library item and calculates nothing."""

    assert not cloning.needs_item
    assert not cloning.input_group.isVisibleTo(cloning)
    assert not cloning.run_bar.isVisibleTo(cloning)
    assert not cloning.run_bar.button.isEnabled()
    assert cloning.notice.level() == "info"
    assert cloning.notice.text() == GUIDE_PAGE_NOTICE


def test_a_guide_keeps_its_article_when_the_library_selection_changes(cloning):
    shown = cloning.article.article_id
    cloning.set_item("some-other-item")
    assert cloning.item_id == "some-other-item"
    assert cloning.article.article_id == shown
    assert cloning.title_block.text() == cloning.article.title


@pytest.mark.parametrize("guide_type", list(GUIDES))
def test_the_screen_opens_on_the_key_facts_only(qtbot, library, guide_type):
    screen = _screen(qtbot, library, guide_type)
    assert screen.shown_sections() == [FACTS_SECTION]
    assert list(screen._sections) == [FACTS_SECTION, *LIST_HEADINGS, CITATIONS_SECTION]
    assert screen.sections_bar.isVisibleTo(screen)


def test_the_article_on_screen_is_the_services_article(cloning):
    cloning.select_strategy("Gibson assembly")
    article = cloning.article
    assert article.title == "Gibson assembly"
    status, instructions = guide_support_status(article)
    assert cloning.title_block.text() == article.title
    assert article.article_id in cloning.caption_block.text()
    assert cloning.summary_block.text() == article.summary
    assert article.principle in cloning.principle_block.text()
    assert status in cloning.status_block.text()
    assert cloning.support_block.text() == instructions
    assert cloning.warning_bar.text() == article.warning
    assert cloning.fact_pairs() == [
        (row["Fact"], row["Detail"]) for row in guide_fact_rows(article)
    ]
    for heading, values in guide_list_sections(article):
        assert cloning.lists[heading].items() == list(values)
    assert len(cloning.citation_lines()) == len(article.references)
    assert article.references[0].citation in cloning.citation_lines()[0]


def test_choosing_another_strategy_replaces_the_article(cloning):
    cloning.select_strategy("Gibson assembly")
    gibson = cloning.lists["Components"].items()
    cloning.select_strategy("TA cloning")
    assert cloning.article.title == "TA cloning"
    assert cloning.title_block.text() == "TA cloning"
    assert cloning.lists["Components"].items() != gibson
    # The sections come back in the same order, still opening on the facts only.
    assert cloning.shown_sections() == [FACTS_SECTION]


def test_reset_goes_back_to_the_first_strategy(cloning):
    first = cloning.strategy_titles()[0]
    cloning.select_strategy(cloning.strategy_titles()[-1])
    cloning.reset_button.click()
    assert cloning.article.title == first
    assert cloning.notice.text() == GUIDE_PAGE_NOTICE


@pytest.mark.parametrize("guide_type", list(GUIDES))
def test_a_guide_saves_nothing_and_launches_nothing(qtbot, library, guide_type):
    """Read-only, as the web guide states: no export, no hand-off, no tool launch."""

    screen = _screen(qtbot, library, guide_type)
    assert screen.save_buttons() == []
    assert screen.method_box.text() == GUIDE_READ_ONLY_NOTE
    assert not screen.change_item_button.isVisibleTo(screen)


def test_the_cas13_articles_keep_their_educational_only_caution(qtbot, library):
    screen = _screen(qtbot, library, CRISPR)
    screen.select_strategy("Cas13a")
    assert "does not implement Cas13 guide design" in screen.warning_bar.text()
    status, _instructions = guide_support_status(screen.article)
    assert status == "Educational reference only"
    screen.select_strategy("Streptococcus pyogenes Cas9 (SpCas9)")
    assert "CRISPR-Cas Guide RNA and PAM Finder" in screen.support_block.text()


def _web_guide(route: str, strategy_key: str, title: str) -> AppTest:
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = route
    app.query_params["token"] = TOKEN
    app.run()
    assert not app.exception
    app.selectbox(key=f"scientific_guide_{strategy_key}_strategy_v2160").set_value(title).run()
    assert not app.exception
    return app


def _web_text(app) -> str:
    parts = [*app.subheader, *app.markdown, *app.caption, *app.info, *app.warning]
    return "\n".join(str(item.value) for item in parts)


@pytest.mark.parametrize("guide_type", list(GUIDES))
def test_both_guides_show_the_same_article(qtbot, library, guide_type):
    """Every sentence the web guide shows for one strategy is on the Mac screen."""

    _screen_class, route, strategy_key = GUIDES[guide_type]
    article = search_guides(guide_type=guide_type)[0]
    app = _web_guide(route, strategy_key, article.title)
    web = _web_text(app)

    screen = _screen(qtbot, library, guide_type)
    screen.select_strategy(article.title)
    for tick in screen._sections.values():
        tick.setChecked(True)  # the web page shows every part at once
    # Every word the screen puts on a label, with Qt's rich-text escaping undone.
    native = unescape("\n".join(label.text() for label in screen.findChildren(QLabel)))

    status, instructions = guide_support_status(article)
    wanted = [
        article.title,
        article.summary,
        article.principle,
        status,
        instructions,
        article.warning,
        GUIDE_PAGE_NOTICE,
        *(f"{name}" for name, _value in article.facts),
        *(value for _name, value in article.facts),
        *(value for _heading, values in guide_list_sections(article) for value in values),
        *(reference.citation for reference in article.references),
    ]
    for sentence in wanted:
        assert sentence in web, f"the web guide lost: {sentence}"
        assert sentence in native, f"the Mac screen lost: {sentence}"


def test_a_guide_does_not_name_the_selected_sequence(qtbot, library, write_genbank):
    """A tool names the item it works on; a guide works on none, so it names none."""

    from cloneone.desktop.lock import LockState
    from cloneone.desktop.main_window import MainWindow
    from cloneone.desktop.tool_catalog import entry_for_route

    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    write_genbank(library.root / folder / "insert.gb", "ATGC" * 50)
    library.scan()
    record = library.index.by_path(f"{folder}/insert.gb")
    window = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(window)
    window.open_item(record.item_id)

    window.open_tool(entry_for_route("orf-finder"))
    screen = window.tool_pane.native_screen()
    screen.set_item(record.item_id)  # a tool opens empty and is loaded in
    assert record.name in screen.item_label.text()

    window.open_tool(entry_for_route("guide-cloning-strategy"))
    guide = window.tool_pane.native_screen()
    assert guide.route == "guide-cloning-strategy"
    assert record.name not in guide.item_label.text()
    assert window.tool_pane.title_label.text() == "Cloning Strategy"
    window._quit_confirmed = True  # qtbot closes it; no quit confirmation is wanted
