"""Shared CloneOne branding for user-facing downloads.

The public application does not persist sequence content. This module adds a
small provenance block at the moment a user requests a download, while leaving
biological sequence characters and table values unchanged.
"""

from __future__ import annotations

import io
import json
import re
import zipfile
from collections.abc import Mapping
from datetime import UTC, datetime
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

from PIL import Image, ImageDraw, ImageEnhance, ImageFont
from PIL.PngImagePlugin import PngInfo
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen import canvas

try:  # Keep the public UI importable in minimal test/runtime environments.
    from pypdf import PdfReader, PdfWriter
except ModuleNotFoundError:  # pragma: no cover - exercised only without optional PDF dependency.
    PdfReader = None  # type: ignore[assignment,misc]
    PdfWriter = None  # type: ignore[assignment,misc]

from cloneone import __version__

_LOGO_PATH = Path(__file__).resolve().parents[1] / "assets" / "cloneone_logo.png"
_FASTA_SUFFIXES = {".fa", ".fasta", ".fas", ".fna", ".ffn", ".frn", ".faa"}


def safe_export_stem(value: str, *, fallback: str = "CloneOne_output") -> str:
    """Return a portable basename while preserving a user's chosen output name."""
    cleaned = "".join(
        character if character.isalnum() or character in {"-", "_", "."} else "_"
        for character in str(value or "").strip()
    )
    cleaned = cleaned.strip("._")[:120]
    return cleaned or fallback


def export_metadata(*, tool: str = "") -> dict[str, str]:
    """Return the immutable branding values for one download event."""
    downloaded_at = datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")
    return {
        "application": "CloneOne",
        "version": str(__version__),
        "downloaded_at_utc": downloaded_at,
        "tool": str(tool or "CloneOne"),
    }


def _branding_line(metadata: Mapping[str, str]) -> str:
    return (
        "CloneOne | Version: "
        f"{metadata['version']} | Downloaded: {metadata['downloaded_at_utc']} | Tool: {metadata['tool']}"
    )


def _visible_branding_line(metadata: Mapping[str, str]) -> str:
    return f"CloneOne v{metadata['version']} · {metadata['downloaded_at_utc'][:10]} UTC"


def _decode_text(data: Any) -> str:
    if isinstance(data, bytes):
        return data.decode("utf-8", errors="replace")
    return str(data or "")


def _brand_genbank(text: str, line: str) -> str:
    comment = "COMMENT     " + line
    lines = text.splitlines()
    if lines and lines[0].startswith("LOCUS"):
        lines.insert(1, comment)
        return "\n".join(lines) + ("\n" if text.endswith(("\n", "\r")) else "")
    return comment + "\n" + text


def _brand_json(text: str, metadata: Mapping[str, str]) -> str:
    try:
        value = json.loads(text)
    except json.JSONDecodeError:
        return f"# {_branding_line(metadata)}\n{text}"
    if isinstance(value, dict):
        payload = dict(value)
        payload["_cloneone_export"] = dict(metadata)
    else:
        payload = {"_cloneone_export": dict(metadata), "records": value}
    return json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n"


def _clean_fasta_headers(text: str) -> str:
    """Keep FASTA headers first and remove application branding from them."""
    had_trailing_newline = text.endswith(("\n", "\r"))
    lines = text.lstrip().splitlines()
    cleaned: list[str] = []
    cloneone_token = re.compile(
        r"(?i)(?<![A-Za-z0-9])clone[-_ ]?one(?:[_ ]v?\d+(?:\.\d+)*)?[_ ]*"
    )
    for line in lines:
        if not line.startswith(">"):
            cleaned.append(line)
            continue
        header = cloneone_token.sub("", line[1:])
        header = re.sub(r"\s{2,}", " ", header).strip(" _-|;")
        cleaned.append(">" + (header or "sequence"))
    result = "\n".join(cleaned)
    return result + ("\n" if had_trailing_newline or result else "")


def brand_text_export(
    data: Any,
    *,
    file_name: str,
    mime: str = "text/plain",
    tool: str = "",
) -> str:
    """Add parser-conscious CloneOne metadata to a text-based export."""
    text = _decode_text(data)
    metadata = export_metadata(tool=tool)
    line = _branding_line(metadata)
    suffix = Path(str(file_name or "")).suffix.casefold()
    media = str(mime or "").casefold()
    if suffix == ".json" or "json" in media:
        return _brand_json(text, metadata)
    if suffix in {".gb", ".gbk", ".genbank"} or "genbank" in media:
        return _brand_genbank(text, line)
    if suffix in _FASTA_SUFFIXES or "fasta" in media:
        # A FASTA download must begin with its biological record header. Do not
        # prepend application provenance or place CloneOne branding in headers.
        return _clean_fasta_headers(text)
    if suffix == ".csv" or "csv" in media:
        # CSV cannot carry a graphical image. Two visible parser-safe comment
        # rows provide the wordmark and provenance without changing the table.
        return (
            "# CloneOne\n"
            f"# Version: {metadata['version']} | "
            f"Downloaded: {metadata['downloaded_at_utc'][:10]} UTC | "
            f"Tool: {metadata['tool']}\n"
            f"{text}"
        )
    return f"# {line}\n{text}"


def _light_logo(width: int) -> Image.Image:
    logo = Image.open(_LOGO_PATH).convert("RGBA")
    max_width = max(64, min(150, int(width * 0.09)))
    max_height = max(32, int(max_width * logo.height / logo.width))
    logo.thumbnail((max_width, max_height), Image.Resampling.LANCZOS)
    alpha = ImageEnhance.Brightness(logo.getchannel("A")).enhance(0.32)
    logo.putalpha(alpha)
    return logo


def _brand_font(size: int) -> ImageFont.ImageFont:
    for name in (
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf",
        "DejaVuSans.ttf",
        "Arial.ttf",
    ):
        try:
            return ImageFont.truetype(name, size=max(8, int(size)))
        except OSError:
            continue
    return ImageFont.load_default()


def _brand_raster(
    data: Any,
    *,
    output_format: str,
    file_name: str = "",
    tool: str = "",
    dpi: int | None = None,
) -> bytes:
    """Add a small visible logo/version/date in a reserved bottom-right band."""
    raw = data if isinstance(data, bytes) else bytes(data)
    with Image.open(io.BytesIO(raw)) as source:
        original_info = dict(source.info)
        image = source.convert("RGBA")
    width, height = image.size
    metadata = export_metadata(tool=tool)
    visible_line = _visible_branding_line(metadata)
    padding = max(10, min(28, int(min(width, height) * 0.018)))
    logo = _light_logo(width)
    font_size = max(9, min(22, int(width * 0.013)))
    font = _brand_font(font_size)
    probe = ImageDraw.Draw(Image.new("RGBA", (1, 1)))
    text_box = probe.textbbox((0, 0), visible_line, font=font)
    text_width = max(1, text_box[2] - text_box[0])
    text_height = max(1, text_box[3] - text_box[1])
    block_width = logo.width + padding + text_width
    footer_height = max(logo.height, text_height) + 2 * padding
    canvas_width = max(width, block_width + 2 * padding)
    canvas_image = Image.new(
        "RGBA",
        (canvas_width, height + footer_height),
        (252, 253, 250, 255),
    )
    canvas_image.alpha_composite(image, (0, 0))
    block_x = canvas_image.width - block_width - padding
    logo_position = (block_x, height + (footer_height - logo.height) // 2)
    canvas_image.alpha_composite(logo, logo_position)
    draw = ImageDraw.Draw(canvas_image)
    draw.text(
        (
            block_x + logo.width + padding,
            height + footer_height / 2,
        ),
        visible_line,
        fill=(32, 48, 56, 175),
        font=font,
        anchor="lm",
    )

    output = io.BytesIO()
    existing_dpi = original_info.get("dpi", (300, 300))
    if isinstance(existing_dpi, (tuple, list)):
        existing_dpi = existing_dpi[0]
    selected_dpi = max(72, int(dpi or round(float(existing_dpi))))
    if output_format.casefold() in {"jpeg", "jpg"}:
        flattened = Image.new("RGB", canvas_image.size, "white")
        flattened.paste(canvas_image, mask=canvas_image.getchannel("A"))
        exif = flattened.getexif()
        exif[270] = _branding_line(metadata)
        exif[305] = "CloneOne"
        flattened.save(output, format="JPEG", quality=95, dpi=(selected_dpi, selected_dpi), exif=exif)
    elif output_format.casefold() in {"tiff", "tif"}:
        canvas_image.save(
            output,
            format="TIFF",
            dpi=(selected_dpi, selected_dpi),
            description=_branding_line(metadata),
        )
    else:
        png_info = PngInfo()
        png_info.add_text("Software", "CloneOne")
        png_info.add_text("CloneOne-Version", metadata["version"])
        png_info.add_text("CloneOne-Download-Date-UTC", metadata["downloaded_at_utc"])
        png_info.add_text("CloneOne-Tool", metadata["tool"])
        canvas_image.save(
            output,
            format="PNG",
            dpi=(selected_dpi, selected_dpi),
            pnginfo=png_info,
        )
    return output.getvalue()


def brand_png(data: Any, *, file_name: str = "", tool: str = "", dpi: int | None = None) -> bytes:
    """Add visible CloneOne provenance in a reserved bottom-right band.

    The extra band prevents the mark from covering map lines, labels, or other
    scientific content. Full provenance also remains in PNG metadata.
    """
    return _brand_raster(data, output_format="PNG", file_name=file_name, tool=tool, dpi=dpi)


def brand_svg(data: Any, *, tool: str = "") -> str:
    """Add non-rendering provenance metadata to an SVG export."""
    text = _decode_text(data)
    metadata = export_metadata(tool=tool)
    metadata_xml = (
        "<metadata><CloneOne application=\"CloneOne\" "
        f"version=\"{escape(metadata['version'])}\" "
        f"downloaded_at_utc=\"{escape(metadata['downloaded_at_utc'])}\" "
        f"tool=\"{escape(metadata['tool'])}\"/></metadata>"
    )
    if "</svg>" in text:
        return text.replace("</svg>", metadata_xml + "</svg>", 1)
    return metadata_xml + text


def brand_archive(data: Any, *, tool: str = "") -> bytes:
    """Add a small provenance sidecar to ZIP-based workflow exports."""
    raw = data if isinstance(data, bytes) else bytes(data)
    metadata = export_metadata(tool=tool)
    sidecar = (_branding_line(metadata) + "\n").encode("utf-8")
    output = io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(raw), "r") as source, zipfile.ZipFile(
        output, "w", compression=zipfile.ZIP_DEFLATED
    ) as target:
        for item in source.infolist():
            target.writestr(item, source.read(item.filename))
        target.writestr("CloneOne_EXPORT_METADATA.txt", sidecar)
    return output.getvalue()


def brand_pdf(data: Any, *, tool: str = "") -> bytes:
    """Add a visible top header band and PDF metadata to an existing report."""
    raw = data if isinstance(data, bytes) else bytes(data)
    metadata = export_metadata(tool=tool)
    if PdfReader is None or PdfWriter is None:
        # The packaged application declares pypdf.  This conservative fallback
        # keeps stripped-down deployments usable and leaves a parser-safe PDF
        # comment carrying the same provenance when the optional dependency is
        # unavailable.
        marker = ("\n% " + _branding_line(metadata) + "\n").encode("utf-8")
        return raw + marker
    reader = PdfReader(io.BytesIO(raw))
    writer = PdfWriter()
    for page in reader.pages:
        width = float(page.mediabox.width)
        height = float(page.mediabox.height)
        header_height = 42.0
        branded_page = writer.add_blank_page(width=width, height=height + header_height)
        branded_page.merge_page(page)
        overlay_buffer = io.BytesIO()
        overlay = canvas.Canvas(overlay_buffer, pagesize=(width, height + header_height))
        overlay.setFillColorRGB(0.988, 0.992, 0.980)
        overlay.rect(0, height, width, header_height, stroke=0, fill=1)
        text_x = 82.0
        if _LOGO_PATH.exists():
            logo_width = min(48, max(36, width * 0.060))
            logo_height = logo_width * 887 / 1774
            overlay.drawImage(
                ImageReader(str(_LOGO_PATH)),
                24,
                height + (header_height - logo_height) / 2,
                width=logo_width,
                height=logo_height,
                preserveAspectRatio=True,
                mask="auto",
            )
            text_x = 24 + logo_width + 10
        overlay.setFillColorRGB(0.12, 0.19, 0.22)
        overlay.setFont("Helvetica-Bold", 9.5)
        overlay.drawString(text_x, height + 24, f"CloneOne v{metadata['version']}")
        overlay.setFillColorRGB(0.31, 0.39, 0.42)
        overlay.setFont("Helvetica", 7.5)
        overlay.drawString(
            text_x,
            height + 11,
            f"Downloaded: {metadata['downloaded_at_utc'][:10]} UTC · Tool: {metadata['tool']}",
        )
        overlay.save()
        overlay_buffer.seek(0)
        branded_page.merge_page(PdfReader(overlay_buffer).pages[0])
    writer.add_metadata(
        {
            "/Producer": "CloneOne",
            "/Creator": "CloneOne",
            "/CloneOneVersion": metadata["version"],
            "/CloneOneDownloadDateUTC": metadata["downloaded_at_utc"],
            "/CloneOneTool": metadata["tool"],
        }
    )
    output = io.BytesIO()
    writer.write(output)
    return output.getvalue()


def brand_export(
    data: Any,
    *,
    file_name: str,
    mime: str = "application/octet-stream",
    tool: str = "",
) -> bytes | str:
    """Brand one download according to its file type."""
    media = str(mime or "").casefold()
    suffix = Path(str(file_name or "")).suffix.casefold()
    if suffix == ".png" or media == "image/png":
        return brand_png(data, file_name=file_name, tool=tool)
    if suffix in {".jpg", ".jpeg"} or media == "image/jpeg":
        return _brand_raster(data, output_format="JPEG", file_name=file_name, tool=tool)
    if suffix in {".tif", ".tiff"} or media == "image/tiff":
        return _brand_raster(data, output_format="TIFF", file_name=file_name, tool=tool)
    if suffix == ".pdf" or media == "application/pdf":
        return brand_pdf(data, tool=tool)
    if suffix == ".svg" or media == "image/svg+xml":
        return brand_svg(data, tool=tool)
    if suffix in {".zip", ".xlsx"} or media in {
        "application/zip",
        "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
    }:
        return brand_archive(data, tool=tool)
    if suffix in {".txt", ".csv", ".fasta", ".fa", ".fas", ".fna", ".ffn", ".frn", ".faa", ".gb", ".gbk", ".genbank", ".json"} or media.startswith("text/") or "json" in media:
        return brand_text_export(data, file_name=file_name, mime=mime, tool=tool)
    return data


def branded_download_button(
    container: Any,
    label: str,
    data: Any,
    file_name: str,
    mime: str = "application/octet-stream",
    *,
    tool: str = "",
    **kwargs: Any,
) -> Any:
    """Render a Streamlit download button with automatic CloneOne branding."""
    return container.download_button(
        label=label,
        data=brand_export(data, file_name=file_name, mime=mime, tool=tool),
        file_name=file_name,
        mime=mime,
        **kwargs,
    )


__all__ = [
    "brand_archive",
    "brand_export",
    "brand_pdf",
    "brand_png",
    "brand_svg",
    "brand_text_export",
    "branded_download_button",
    "safe_export_stem",
]
