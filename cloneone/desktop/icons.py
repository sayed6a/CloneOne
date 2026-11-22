"""Line icons from the approved preview, drawn from SVG at any size."""

from __future__ import annotations

from functools import lru_cache

from PySide6.QtCore import QByteArray, QRectF, Qt
from PySide6.QtGui import QIcon, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer

_FOLDER = (
    '<path d="M3 6.5A1.5 1.5 0 0 1 4.5 5H9l2 2.5h8.5A1.5 1.5 0 0 1 21 9v9.5'
    'a1.5 1.5 0 0 1-1.5 1.5h-15A1.5 1.5 0 0 1 3 18.5z"/>'
)

ICONS = {
    "import": '<path d="M12 3v11"/><path d="M7.5 9.5L12 14l4.5-4.5"/><path d="M4 15v4.5h16V15"/>',
    "new_sequence": '<path d="M6 3h8l4 4v14H6z"/><path d="M14 3v4h4"/><path d="M12 11v6"/>'
    '<path d="M9 14h6"/>',
    "new_folder": _FOLDER + '<path d="M12 11v6"/><path d="M9 14h6"/>',
    "sequence": '<path d="M3 7h12"/><path d="M3 12h18"/><path d="M3 17h9"/>'
    '<path d="M13 4l3 3-3 3"/>',
    "primers": '<path d="M3 9h13"/><path d="M13 6l3 3-3 3"/><path d="M21 15H8"/>'
    '<path d="M11 12l-3 3 3 3"/>',
    "digest": '<circle cx="6" cy="7" r="2.5"/><circle cx="6" cy="17" r="2.5"/>'
    '<path d="M8.2 8.3L20 18"/><path d="M8.2 15.7L20 6"/>',
    "plasmids": '<circle cx="12" cy="12" r="7.5"/>'
    '<path d="M12 4.5a7.5 7.5 0 0 1 7.5 7.5" stroke-width="3.2"/>',
    "cloning": '<circle cx="12" cy="14" r="6.5"/><path d="M12 2.5v7"/><path d="M9 6.5l3 3 3-3"/>',
    "crispr": '<circle cx="12" cy="12" r="7.5"/><circle cx="12" cy="12" r="2.2"/>'
    '<path d="M12 2v3"/><path d="M12 19v3"/><path d="M2 12h3"/><path d="M19 12h3"/>',
    "eukaryotic": '<circle cx="12" cy="12" r="8.5"/><circle cx="13.5" cy="10.5" r="3"/>',
    "verify": '<path d="M2.5 15c1.6 0 1.8-8 3.4-8s1.8 11 3.4 11 1.8-7 3.4-7 1.6 4 3.2 4"/>'
    '<path d="M16.5 6l2 2 3.5-4"/>',
    "guides": '<path d="M4 5.5A1.5 1.5 0 0 1 5.5 4H11v16H5.5A1.5 1.5 0 0 1 4 18.5z"/>'
    '<path d="M20 5.5A1.5 1.5 0 0 0 18.5 4H13v16h5.5a1.5 1.5 0 0 0 1.5-1.5z"/>',
    "file": '<path d="M6 3h8l4 4v14H6z"/><path d="M14 3v4h4"/><path d="M9 13h6"/>'
    '<path d="M9 17h6"/>',
    "goi_optimization": '<path d="M3 13h9"/><path d="M17 20V5"/><path d="M13.3 8.7L17 5l3.7 3.7"/>',
    "construct_annotation": '<circle cx="10" cy="13" r="6.5"/><path d="M15 8.5l6-4.5"/>'
    '<path d="M18.2 6.2l2 2.6"/>',
    "protein_analysis": '<circle cx="5" cy="13" r="2.2"/><circle cx="11" cy="13" r="2.2"/>'
    '<circle cx="16.5" cy="9" r="4"/><path d="M19.5 12L22 14.5"/>',
    "rna_analysis": '<path d="M3 8c3.5 0 3.5 9 7 9s3.5-9 7-9 2.5 4 4 4"/><path d="M6 8h8"/>'
    '<path d="M10 17h8"/>',
    "lambda_red": '<path d="M5 20l6.5-15"/><path d="M9.3 10.5L19 20"/><path d="M9 5h4"/>',
    "help": '<circle cx="12" cy="12" r="8.5"/>'
    '<path d="M9.7 9.6a2.4 2.4 0 1 1 2.8 2.6v1.3"/><path d="M12.5 16.8h.01"/>',
    "folder": _FOLDER,
    "project": _FOLDER + '<path d="M3 11h18"/>',
    "mac": '<rect x="3" y="5" width="18" height="12" rx="1.5"/><path d="M2 20h20"/>',
    "recent": '<circle cx="12" cy="12" r="8.5"/><path d="M12 7.5V12l3 2"/>',
    "star": '<path d="M12 3.5l2.6 5.4 5.9.8-4.3 4.1 1 5.8L12 16.8l-5.2 2.8 1-5.8'
    '-4.3-4.1 5.9-.8z"/>',
    "trash": '<path d="M4 7h16"/><path d="M9 7V4.5h6V7"/><path d="M6.5 7l1 13h9l1-13"/>',
    "pending": '<path d="M3 9h13"/><path d="M13 6l3 3-3 3"/><path d="M21 15H8"/>'
    '<path d="M11 12l-3 3 3 3"/>',
    "circular": '<circle cx="12" cy="12" r="7.5"/>'
    '<path d="M12 4.5a7.5 7.5 0 0 1 7.5 7.5" stroke-width="3"/>',
    "linear": '<path d="M3 8v8"/><path d="M3 12h15"/><path d="M15 8.5l3.5 3.5-3.5 3.5"/>',
    "oligo": '<path d="M4 14h13"/><path d="M13 10l4 4"/>',
    "protein": '<circle cx="5.5" cy="12" r="2.3"/><circle cx="12" cy="12" r="2.3"/>'
    '<circle cx="18.5" cy="12" r="2.3"/>',
    "trace": '<path d="M2 16c1.5 0 1.7-9 3.2-9s1.7 11 3.2 11 1.7-8 3.2-8 1.7 6 3.2 6 1.7-4 3.2-4'
    ' 1.5 3 3 3"/>',
    "attachment": '<path d="M6 3h8l4 4v14H6z"/><path d="M14 3v4h4"/>',
    "search": '<circle cx="11" cy="11" r="6.5"/><path d="M16 16l4.5 4.5"/>',
    # The expand/collapse chevrons: a list that opens downwards points down
    # when there is more to see, and up when it is already open.
    "expand_more": '<path d="M6 9.5l6 6 6-6"/>',
    "expand_less": '<path d="M6 14.5l6-6 6 6"/>',
}


def svg(name: str, colour: str) -> str:
    """SVG text for an icon; ``star_filled`` is the star painted solid."""
    if name == "star_filled":
        body = ICONS["star"].replace("<path", f'<path fill="{colour}"')
        return (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" stroke="none">'
            f"{body}</svg>"
        )
    return (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" '
        f'stroke="{colour}" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">'
        f"{ICONS[name]}</svg>"
    )


@lru_cache(maxsize=256)
def icon(name: str, colour: str = "#33373D", size: int = 20) -> QIcon:
    renderer = QSvgRenderer(QByteArray(svg(name, colour).encode("utf-8")))
    result = QIcon()
    for scale in (1, 2):
        pixmap = QPixmap(size * scale, size * scale)
        pixmap.fill(Qt.GlobalColor.transparent)
        pixmap.setDevicePixelRatio(scale)
        painter = QPainter(pixmap)
        renderer.render(painter, QRectF(0, 0, size, size))
        painter.end()
        result.addPixmap(pixmap)
    return result
