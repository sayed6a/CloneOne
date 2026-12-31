"""Read library files with the same parsers CloneOne uses for uploads."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.deployment import GENOME_FILE_LIMIT_BYTES
from cloneone.legacy import ab1_tools
from cloneone.services import sequence_io

SEQUENCE_EXTENSIONS = (
    ".gb",
    ".gbk",
    ".genbank",
    ".ape",
    ".fasta",
    ".fa",
    ".fas",
    ".fna",
    ".ffn",
    ".faa",
    ".pep",
    ".embl",
    ".dna",
    ".gp",
    ".gpt",
    ".txt",
    ".seq",
)
TRACE_EXTENSIONS = (".ab1", ".abi")
MAX_ITEM_BYTES = GENOME_FILE_LIMIT_BYTES
OLIGO_MAX_LENGTH = 80

_ATTACHMENT_LABELS = {
    ".png": "Image",
    ".jpg": "Image",
    ".jpeg": "Image",
    ".tif": "Image",
    ".tiff": "Image",
    ".gif": "Image",
    ".svg": "Image",
    ".csv": "Table",
    ".tsv": "Table",
    ".xlsx": "Table",
    ".pdf": "PDF",
}


def item_kind(path: Path) -> str:
    suffix = Path(path).suffix.lower()
    if suffix in SEQUENCE_EXTENSIONS:
        return "sequence"
    if suffix in TRACE_EXTENSIONS:
        return "trace"
    return "attachment"


@dataclass
class ItemContent:
    documents: list[SequenceDocument] = field(default_factory=list)
    trace: ab1_tools.AB1Record | None = None
    error: str = ""
    too_large: bool = False


@dataclass(frozen=True)
class ItemSummary:
    type_label: str
    length: int | None
    unit: str
    topology: str
    description: str
    search_text: str


def read_item(path: Path) -> ItemContent:
    """Read one library file. File problems are reported in ``error``, never raised."""
    path = Path(path)
    kind = item_kind(path)
    if kind == "attachment":
        return ItemContent()
    try:
        size = path.stat().st_size
    except OSError as exc:
        return ItemContent(error=f"CloneOne could not open this file: {exc.strerror or exc}.")
    if size == 0:
        return ItemContent(error="This file is empty.")
    if size > MAX_ITEM_BYTES:
        return ItemContent(
            too_large=True,
            error=(
                f"This file is {size / 2**20:.1f} MB; CloneOne opens files up to "
                f"{MAX_ITEM_BYTES // 2**20} MB."
            ),
        )
    try:
        if kind == "trace":
            return ItemContent(trace=ab1_tools.parse_ab1_bytes(path.read_bytes(), path.name))
        documents = sequence_io.parse_project_sequence(path)
    except Exception as exc:  # noqa: BLE001 - every parser failure becomes a readable reason.
        reason = str(exc).strip()
        if not reason:
            reason = (
                "the AB1 chromatogram reader (Biopython) rejected one of its data blocks."
                if kind == "trace"
                else f"its reader stopped with {type(exc).__name__}."
            )
        return ItemContent(error=f"CloneOne could not read this file: {reason}")
    if not documents:
        return ItemContent(error="CloneOne found no sequence record in this file.")
    return ItemContent(documents=list(documents))


def _document_type(document: SequenceDocument) -> tuple[str, str]:
    if document.molecule_type is MoleculeType.PROTEIN:
        return "Protein", "aa"
    if document.molecule_type is MoleculeType.RNA:
        return "RNA", "nt"
    if str(document.topology).lower() == "circular":
        return "Circular DNA", "bp"
    if len(document.sequence) <= OLIGO_MAX_LENGTH:
        return "Oligo", "nt"
    return "Linear DNA", "bp"


def summarize(path: Path, content: ItemContent) -> ItemSummary:
    path = Path(path)
    kind = item_kind(path)
    if kind == "attachment":
        label = _ATTACHMENT_LABELS.get(path.suffix.lower(), "File")
        return ItemSummary(label, None, "", "", "", "")
    if content.error:
        label = "Sanger read" if kind == "trace" else "Sequence file"
        return ItemSummary(label, None, "", "", content.error, "")
    if content.trace is not None:
        return ItemSummary("Sanger read", len(content.trace.sequence), "bases", "", "", "")
    first = content.documents[0]
    type_label, unit = _document_type(first)
    description = first.description if first.description not in ("", first.name) else ""
    if len(content.documents) > 1:
        count = f"{len(content.documents)} records"
        description = f"{description} · {count}" if description else count
    words = []
    for document in content.documents:
        words.append(document.name)
        for feature in document.features:
            words.extend(str(feature.get(key) or "") for key in ("label", "type"))
    search_text = " ".join(word for word in words if word)
    return ItemSummary(
        type_label, len(first.sequence), unit, str(first.topology or ""), description, search_text
    )
