"""Colours and the window stylesheet, taken from the approved preview."""

from __future__ import annotations

COLOURS = {
    "ink": "#1D1D1F",
    "ink2": "#4A4F57",
    "muted": "#5F6570",
    "line": "#DADDE1",
    "line_soft": "#EEF0F2",
    "sidebar": "#F2F3F5",
    "toolbar": "#F6F7F8",
    "panel": "#FAFAFB",
    "window": "#FFFFFF",
    "selection": "#145DA0",
    "selection_soft": "#DCE6F3",
    "navy": "#073B7C",
    "teal": "#007C79",
    "site": "#1565C0",
    "site_soft": "#CFE3F7",
    "banner": "#FFF4D6",
    "banner_ink": "#5C4300",
    "leader": "#8D939C",
    "ring": "#C3C8CF",
    "warn": "#8A5A00",
    "urgent": "#B42318",
}


def stylesheet() -> str:
    c = COLOURS
    return f"""
QMainWindow, QWidget#centralArea {{ background: {c["window"]}; }}
QToolBar {{ background: {c["toolbar"]}; border: 0; border-bottom: 1px solid {c["line"]};
    padding: 4px 8px; spacing: 2px; }}
QToolBar QToolButton {{ color: #33373D; font-size: 11px; padding: 3px 6px; border-radius: 7px; }}
QToolBar QToolButton:hover {{ background: #E6E8EB; }}
QToolBar QToolButton::menu-indicator {{ image: none; width: 0px; }}
QToolBar QToolButton:checked, QToolBar QToolButton:pressed {{ background: {c["selection_soft"]};
    color: #0E4A85; }}
QLineEdit#searchField {{ border: 1px solid #CFD3D9; border-radius: 7px; padding: 4px 8px;
    min-width: 220px; background: {c["window"]}; }}
QWidget#sidebarPanel, QTreeWidget#sidebarTree {{ background: {c["sidebar"]}; border: 0; }}
QTreeWidget#sidebarTree {{ font-size: 13px; outline: 0;
    selection-background-color: transparent; selection-color: {c["ink"]}; }}
QTreeWidget#sidebarTree::item {{ padding: 3px 2px; border-top: 1px solid transparent;
    border-bottom: 1px solid transparent; }}
/* What is selected is marked on the name itself, in navy: edges that ran the
   width of both columns read as a rule across the list rather than as one
   row picked out. The row keeps its background, so nothing else moves. */
QTreeWidget#sidebarTree::item:selected, QTreeWidget#sidebarTree::item:selected:active {{
    background: transparent; color: {c["navy"]}; font-weight: 700; }}
QTreeWidget#sidebarTree::item:hover {{ border-top: 1px solid {c["ring"]};
    border-bottom: 1px solid {c["ring"]}; }}
QToolButton#paneKey {{ border: 0; background: transparent; color: {c["muted"]};
    font-size: 9px; padding: 0 4px; }}
QToolButton#paneKey:hover {{ color: {c["ink"]}; background: #E3E5E9; border-radius: 4px; }}
QWidget#sidebarHeader {{ background: {c["sidebar"]}; }}
QToolButton#hideLibrary, QToolButton#showLibrary {{ border: 0; border-radius: 5px;
    color: {c["muted"]}; font-size: 14px; padding: 1px 5px; background: transparent; }}
QToolButton#hideLibrary:hover, QToolButton#showLibrary:hover {{ background: #E3E5E9;
    color: {c["ink"]}; }}
QWidget#libraryStrip {{ background: {c["sidebar"]}; border-right: 1px solid {c["line"]}; }}
/* The dotted lines that part the toolbar into its sections. */
QWidget#toolbarDivider {{ border-left: 2px dotted {c["ring"]}; margin: 6px 5px; }}
/* A scrollbar wide enough to take hold of, always there to be seen. */
QTreeWidget#sidebarTree QScrollBar:vertical {{ width: 12px; background: {c["sidebar"]};
    margin: 0; border: 0; }}
QTreeWidget#sidebarTree QScrollBar::handle:vertical {{ background: {c["ring"]};
    min-height: 32px; border-radius: 6px; margin: 2px; }}
QTreeWidget#sidebarTree QScrollBar::handle:vertical:hover {{ background: {c["muted"]}; }}
QTreeWidget#sidebarTree QScrollBar::add-line:vertical,
QTreeWidget#sidebarTree QScrollBar::sub-line:vertical {{ height: 0; }}
QTreeWidget#sidebarTree QScrollBar::add-page:vertical,
QTreeWidget#sidebarTree QScrollBar::sub-page:vertical {{ background: transparent; }}
QLabel#folderTitle {{ font-size: 17px; font-weight: 700; color: {c["ink"]}; }}
QLabel#folderPath, QLabel#muted {{ font-size: 12px; color: {c["muted"]}; }}
QTableView {{ border: 1px solid {c["line"]}; border-radius: 6px;
    gridline-color: {c["line"]}; font-size: 13px;
    selection-background-color: {c["selection"]}; selection-color: white; }}
QTableView::item {{ padding: 2px 8px; }}
QHeaderView::section {{ background: #F8F9FA; border: 0;
    border-right: 1px solid {c["line"]}; border-bottom: 1px solid {c["line"]};
    padding: 5px 8px; font-size: 12px; font-weight: 600; color: {c["ink2"]}; }}
QHeaderView::section:last {{ border-right: 0; }}
QLabel#readOnlyBanner {{ background: {c["banner"]}; color: {c["banner_ink"]}; padding: 6px 16px;
    border-bottom: 1px solid #E8D9A8; }}
QStatusBar {{ background: {c["toolbar"]}; border-top: 1px solid {c["line"]}; color: {c["ink2"]};
    font-size: 12px; }}
QStatusBar QLabel {{ color: {c["ink2"]}; padding: 0 8px; }}
/* The trial countdown: quiet for most of the year, louder near its end. */
QToolButton#trialStatus {{ border: 0; background: transparent; color: {c["muted"]};
    font-size: 12px; padding: 0 8px; }}
QToolButton#trialStatus:hover {{ text-decoration: underline; }}
QToolButton#trialStatus[level="warn"] {{ color: {c["warn"]}; font-weight: 600; }}
QToolButton#trialStatus[level="urgent"], QToolButton#trialStatus[level="stopped"] {{
    color: {c["urgent"]}; font-weight: 700; }}
QPushButton {{ border: 1px solid #C9CDD3; border-radius: 6px; background: {c["window"]};
    padding: 4px 10px; color: {c["ink"]}; }}
QPushButton:hover {{ background: {c["sidebar"]}; }}
QPushButton#primary {{ background: {c["selection"]}; border-color: {c["selection"]}; color: white;
    font-weight: 600; }}
QPushButton:disabled {{ color: #A3A8AF; }}
/* The bars between the three panes are always there to be taken hold of. */
QSplitter::handle {{ background: {c["line"]}; }}
QSplitter::handle:horizontal {{ width: 10px; margin: 0;
    border-left: 1px solid {c["line_soft"]}; border-right: 1px solid {c["line_soft"]};
    image: none; }}
QSplitter::handle:vertical {{ height: 10px; margin: 0; border-top: 1px solid {c["line_soft"]};
    border-bottom: 1px solid {c["line_soft"]}; }}
QSplitter::handle:hover {{ background: {c["ring"]}; }}
QSplitter::handle:pressed {{ background: {c["selection"]}; }}
"""


def apply(app) -> None:
    """Use the light appearance from the preview, whatever the Mac's setting."""
    from PySide6.QtCore import Qt

    hints = app.styleHints()
    if hasattr(hints, "setColorScheme"):
        hints.setColorScheme(Qt.ColorScheme.Light)
    app.setStyleSheet(stylesheet())
