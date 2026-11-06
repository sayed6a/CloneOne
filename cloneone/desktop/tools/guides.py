"""The three Scientific Guides as native screens.

A guide reads the bundled, versioned catalog in
``cloneone.services.scientific_guides`` and shows one article at a time. It is
read-only: it takes no library item, calculates nothing, saves nothing,
downloads nothing and launches no tool. Choosing a strategy shows its article
at once, so there is no Run button.
"""

from __future__ import annotations

from html import escape

from PySide6.QtWidgets import QComboBox, QVBoxLayout, QWidget

from cloneone.desktop.tools.screen import ToolScreen
from cloneone.desktop.tools.widgets import BulletList, NoticeBar, ReadingBlock
from cloneone.services.scientific_guides import (
    CLONING,
    CRISPR,
    GUIDE_PAGE_DESCRIPTIONS,
    GUIDE_PAGE_NOTICE,
    GUIDE_READ_ONLY_NOTE,
    GUIDE_SUPPORT_NOTE,
    INTEGRATION,
    GuideArticle,
    guide_catalog_caption,
    guide_fact_rows,
    guide_list_sections,
    guide_reference_rows,
    guide_support_status,
    search_guides,
)

FACTS_SECTION = "Key facts"
CITATIONS_SECTION = "Citations and supporting evidence"


class GuideScreen(ToolScreen):
    """One Scientific Guide: a strategy picker and the chosen article."""

    needs_item = False
    guide_type = ""
    method_text = GUIDE_READ_ONLY_NOTE

    def build_settings(self) -> None:
        self.notice.inform(GUIDE_PAGE_NOTICE)
        group = self.add_settings_group("1  Strategy")
        self.strategy_box = QComboBox()
        for article in search_guides(guide_type=self.guide_type):
            self.strategy_box.addItem(article.title, article.article_id)
        self.strategy_box.currentIndexChanged.connect(lambda _index: self.show_article())
        group.add_row("Select strategy", self.strategy_box)
        self.catalog_note = ReadingBlock(guide_catalog_caption(self.guide_type), muted=True)
        group.add_widget(self.catalog_note)
        self.article: GuideArticle | None = None
        self.show_article()

    # -- the chosen article -------------------------------------------------

    def articles(self) -> tuple[GuideArticle, ...]:
        return search_guides(guide_type=self.guide_type)

    def strategy_titles(self) -> list[str]:
        return [self.strategy_box.itemText(index) for index in range(self.strategy_box.count())]

    def selected_article(self) -> GuideArticle | None:
        article_id = self.strategy_box.currentData()
        for article in self.articles():
            if article.article_id == article_id:
                return article
        return None

    def select_strategy(self, title: str) -> None:
        """Show the article with this title, the way the picker shows it."""

        index = self.strategy_box.findText(title)
        if index < 0:
            raise KeyError(f"{self.guide_type} has no strategy called {title!r}.")
        self.strategy_box.setCurrentIndex(index)

    def show_article(self) -> None:
        article = self.selected_article()
        if article is None:
            return
        self.clear_results()
        self.article = article

        self.title_block = ReadingBlock(article.title, size=14, weight=700)
        self.add_result_widget(self.title_block)
        self.caption_block = ReadingBlock(
            f"{article.category} · article {article.article_id} · version {article.version}",
            muted=True,
        )
        self.add_result_widget(self.caption_block)
        self.summary_block = ReadingBlock(article.summary)
        self.add_result_widget(self.summary_block)
        self.principle_block = ReadingBlock(
            f"<b>Principle:</b> {escape(article.principle)}", rich=True
        )
        self.add_result_widget(self.principle_block)

        status, instructions = guide_support_status(article)
        self.add_result_widget(ReadingBlock("CloneOne support", size=13, weight=700))
        self.status_block = ReadingBlock(f"<b>Status:</b> {escape(status)}", rich=True)
        self.add_result_widget(self.status_block)
        self.support_block = ReadingBlock(instructions)
        self.add_result_widget(self.support_block)
        self.add_result_widget(ReadingBlock(GUIDE_SUPPORT_NOTE, muted=True))

        # The article's own caution, in the words the web page warns with.
        self.warning_bar = NoticeBar()
        self.add_result_widget(self.warning_bar)
        self.warning_bar.warn(article.warning)

        # The facts open with the screen; every list waits to be ticked on, so a
        # guide does not arrive as six lists at once.
        self.facts_block = self._facts_widget(article)
        self.add_result_section(FACTS_SECTION, self.facts_block, shown=True)

        self.lists: dict[str, BulletList] = {}
        for heading, values in guide_list_sections(article):
            points = BulletList()
            self.add_result_section(heading, points)
            points.show_items(values)
            self.lists[heading] = points

        self.citations_block = self._citations_widget(article)
        self.add_result_section(CITATIONS_SECTION, self.citations_block)

    def fact_pairs(self) -> list[tuple[str, str]]:
        """The key facts as the screen shows them."""

        return list(self._fact_pairs)

    def citation_lines(self) -> list[str]:
        """One line per citation: the link text and what it supports."""

        return list(self._citation_lines)

    def _facts_widget(self, article: GuideArticle) -> QWidget:
        holder = QWidget()
        layout = QVBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        # Each fact is its own block, so one fact's detail does not run into
        # the next fact's name.
        layout.setSpacing(8)
        self._fact_pairs = [(row["Fact"], row["Detail"]) for row in guide_fact_rows(article)]
        for name, value in self._fact_pairs:
            fact = QWidget()
            lines = QVBoxLayout(fact)
            lines.setContentsMargins(0, 0, 0, 0)
            lines.setSpacing(1)
            lines.addWidget(ReadingBlock(name, weight=700))
            lines.addWidget(ReadingBlock(value))
            layout.addWidget(fact)
        return holder

    def _citations_widget(self, article: GuideArticle) -> QWidget:
        holder = QWidget()
        layout = QVBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        self._citation_lines = []
        for row in guide_reference_rows(article):
            link = f"<a href='{escape(row['URL'], quote=True)}'>{escape(row['Citation'])}</a>"
            layout.addWidget(ReadingBlock(link, rich=True))
            supports = f"Supports: {row['Supports']} · {row['Source role']}"
            layout.addWidget(ReadingBlock(supports, muted=True))
            self._citation_lines.append(f"{row['Citation']} — {supports}")
        return holder

    # -- the frame's hooks --------------------------------------------------

    def reset(self) -> None:
        """Back to the first strategy, with the page notice kept."""

        self.strategy_box.setCurrentIndex(0)
        self.show_article()
        self.notice.inform(GUIDE_PAGE_NOTICE)

    def read_settings(self) -> str:
        return str(self.strategy_box.currentData())

    def run(self, document, settings):
        """A guide calculates nothing: the article is shown as it is chosen."""

        return

    def show_results(self, result) -> None:
        self.show_article()


class CloningStrategyGuideScreen(GuideScreen):
    route = "guide-cloning-strategy"
    guide_type = CLONING
    title = CLONING
    description = GUIDE_PAGE_DESCRIPTIONS[CLONING]


class GenomeIntegrationGuideScreen(GuideScreen):
    route = "guide-genome-integration"
    guide_type = INTEGRATION
    title = INTEGRATION
    description = GUIDE_PAGE_DESCRIPTIONS[INTEGRATION]


class CrisprSystemGuideScreen(GuideScreen):
    route = "guide-crispr-systems"
    guide_type = CRISPR
    title = CRISPR
    description = GUIDE_PAGE_DESCRIPTIONS[CRISPR]
