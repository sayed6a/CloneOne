"""Authoritative registry for public CloneOne tool routes.

The registry contains only static public metadata. Biological sequences, file
names, scientific results and session identifiers must never be added here.
"""

from __future__ import annotations

import importlib
import json
import re
from collections.abc import Callable
from dataclasses import dataclass
from functools import cache, lru_cache
from pathlib import Path

_ID_PATTERN = re.compile(r"^[a-z][a-z0-9_]*$")
_SLUG_PATTERN = re.compile(r"^[a-z0-9]+(?:-[a-z0-9]+)*$")

# Handler identifiers are resolved through this fixed allowlist. The JSON file
# cannot import an arbitrary module or execute user-provided code.
HANDLER_IMPORTS = {
    "goi_optimization": "cloneone.ui.goi_optimization:render_goi_optimization_tool",
    "orf_finder": "cloneone.ui.orf_finder:render_orf_finder_tool",
    "dna_translation": "cloneone.ui.translate:render_translate_tool",
    "reverse_complement": "cloneone.ui.complement_reverse:render_complement_reverse_tool",
    "protein_analysis": "cloneone.ui.protein_analysis:render_protein_analysis_tool",
    "primer_design": "cloneone.ui.design_primers:render_design_primers_tool",
    "restriction_sites": "cloneone.ui.restriction_mapper:render_restriction_mapper_tool",
    "plasmid_map": "cloneone.ui.plasmid_mapper:render_plasmid_mapper_tool",
    "plasmid_design": "cloneone.ui.design_plasmid:render_design_plasmid_tool",
    "crispr_guide_finder": "cloneone.ui.crispr_guide_finder:render_crispr_guide_finder_tool",
    "eukaryotic_sequence_analysis": (
        "cloneone.ui.eukaryotic_tools:render_eukaryotic_sequence_tool"
    ),
    "protein_targeting": "cloneone.ui.eukaryotic_tools:render_protein_targeting_tool",
    "eukaryotic_cassette_validator": (
        "cloneone.ui.eukaryotic_tools:render_eukaryotic_cassette_tool"
    ),
    "prokaryotic_rna_analysis": (
        "cloneone.ui.rna_tools:render_prokaryotic_rna_sequence_analysis_tool"
    ),
    "eukaryotic_rna_analysis": (
        "cloneone.ui.rna_tools:render_eukaryotic_rna_sequence_analysis_tool"
    ),
    "rna_expression_cloning": (
        "cloneone.ui.rna_tools:render_rna_expression_cloning_tool"
    ),
}

BASIC_TOOL_DOMAINS = ("Prokaryotic Analysis", "Eukaryotic Analysis")

PROKARYOTIC_TOOL_GROUP_IDS = (
    (
        "Sequence Analysis",
        (
            "orf_finder",
            "dna_translation",
            "protein_analysis",
            "reverse_complement",
            "prokaryotic_rna_analysis",
        ),
    ),
    (
        "Primer and Mapping",
        ("primer_design", "restriction_sites", "plasmid_map"),
    ),
    (
        "Molecular Design",
        ("plasmid_design", "crispr_guide_finder"),
    ),
)

EUKARYOTIC_TOOL_GROUP_IDS = (
    (
        "Sequence Analysis",
        (
            "eukaryotic_sequence_analysis",
            "protein_targeting",
            "protein_analysis",
            "reverse_complement",
            "eukaryotic_rna_analysis",
        ),
    ),
    (
        "Primer and Mapping",
        ("primer_design", "restriction_sites", "plasmid_map"),
    ),
    (
        "Molecular Design",
        (
            "eukaryotic_cassette_validator",
            "plasmid_design",
            "crispr_guide_finder",
        ),
    ),
)

BASIC_TOOL_DOMAIN_GROUP_IDS = {
    "Prokaryotic Analysis": PROKARYOTIC_TOOL_GROUP_IDS,
    "Eukaryotic Analysis": EUKARYOTIC_TOOL_GROUP_IDS,
}

# Retain the established constant as a compatibility alias for extensions that
# treat Basic Tools as the prokaryotic/default view.
BASIC_TOOL_GROUP_IDS = PROKARYOTIC_TOOL_GROUP_IDS

LEGACY_BASIC_TOOL_LABELS = {
    "Protein Analysis": "Protein Sequence Analysis",
    "Restriction Mapper": "Find Restriction Sites & Map",
    "Plasmid Mapper": "Illustrate Plasmid/Vector/Multiple CDS",
    "Design Plasmid": "Design and Generate Plasmid/Vector",
}


@dataclass(frozen=True)
class PublicReference:
    label: str
    url: str


@dataclass(frozen=True)
class PublicTool:
    tool_id: str
    display_name: str
    slug: str
    handler_id: str
    kind: str
    category: str
    page_title: str
    meta_description: str
    summary: str
    input_summary: tuple[str, ...]
    output_summary: tuple[str, ...]
    search_terms: tuple[str, ...]
    related_tool_ids: tuple[str, ...]
    references: tuple[PublicReference, ...]


def _registry_path() -> Path:
    return Path(__file__).resolve().parent / "data" / "public_tools.json"


def _as_tool(item: dict) -> PublicTool:
    return PublicTool(
        tool_id=str(item["id"]),
        display_name=str(item["display_name"]),
        slug=str(item["slug"]),
        handler_id=str(item["handler_id"]),
        kind=str(item["kind"]),
        category=str(item["category"]),
        page_title=str(item["page_title"]),
        meta_description=str(item["meta_description"]),
        summary=str(item["summary"]),
        input_summary=tuple(str(value) for value in item["input_summary"]),
        output_summary=tuple(str(value) for value in item["output_summary"]),
        search_terms=tuple(str(value) for value in item["search_terms"]),
        related_tool_ids=tuple(str(value) for value in item["related_tool_ids"]),
        references=tuple(
            PublicReference(label=str(reference["label"]), url=str(reference["url"]))
            for reference in item["references"]
        ),
    )


def _validate_registry(tools: tuple[PublicTool, ...]) -> None:
    if len(tools) != len(HANDLER_IMPORTS):
        raise ValueError(
            "The public-tool registry must contain one approved route for every handler."
        )
    ids = {tool.tool_id for tool in tools}
    slugs = {tool.slug for tool in tools}
    if len(ids) != len(tools) or len(slugs) != len(tools):
        raise ValueError("Public tool IDs and slugs must be unique.")
    for tool in tools:
        if not _ID_PATTERN.fullmatch(tool.tool_id):
            raise ValueError(f"Invalid public tool ID: {tool.tool_id}")
        if not _SLUG_PATTERN.fullmatch(tool.slug) or "/" in tool.slug:
            raise ValueError(f"Invalid top-level Streamlit route: {tool.slug}")
        if tool.handler_id not in HANDLER_IMPORTS:
            raise ValueError(f"Unapproved public tool handler: {tool.handler_id}")
        if tool.kind not in {"basic", "workflow"}:
            raise ValueError(f"Invalid public tool kind: {tool.kind}")
        if not tool.page_title.endswith("| CloneOne"):
            raise ValueError(f"Public page title must identify CloneOne: {tool.page_title}")
        if not 50 <= len(tool.meta_description) <= 180:
            raise ValueError(f"Public meta description has an unsuitable length: {tool.tool_id}")
        if not tool.input_summary or not tool.output_summary or not tool.search_terms:
            raise ValueError(f"Public tool metadata is incomplete: {tool.tool_id}")
        if tool.tool_id in tool.related_tool_ids or not set(tool.related_tool_ids) <= ids:
            raise ValueError(f"Invalid related-tool mapping: {tool.tool_id}")
        if any(not reference.url.startswith("https://") for reference in tool.references):
            raise ValueError(f"Public references must use HTTPS: {tool.tool_id}")


@lru_cache(maxsize=1)
def public_tools() -> tuple[PublicTool, ...]:
    data = json.loads(_registry_path().read_text(encoding="utf-8"))
    if not isinstance(data, list):
        raise TypeError("The public-tool registry must be a JSON list.")
    tools = tuple(_as_tool(item) for item in data)
    _validate_registry(tools)
    return tools


def public_tool_by_id(tool_id: str) -> PublicTool:
    for tool in public_tools():
        if tool.tool_id == tool_id:
            return tool
    raise KeyError(f"Unknown public tool ID: {tool_id}")


def public_tool_by_slug(slug: str) -> PublicTool:
    for tool in public_tools():
        if tool.slug == slug:
            return tool
    raise KeyError(f"Unknown public tool route: {slug}")


@cache
def basic_tool_groups(
    domain: str = "Prokaryotic Analysis",
) -> tuple[tuple[str, tuple[PublicTool, ...]], ...]:
    """Return one biological domain's canonical Basic Tools hierarchy."""
    by_id = {tool.tool_id: tool for tool in public_tools() if tool.kind == "basic"}
    try:
        group_ids = BASIC_TOOL_DOMAIN_GROUP_IDS[domain]
    except KeyError as exc:
        raise ValueError(f"Unknown Basic Tools biological group: {domain}") from exc
    groups = tuple(
        (heading, tuple(by_id[tool_id] for tool_id in tool_ids)) for heading, tool_ids in group_ids
    )
    grouped_ids = tuple(tool.tool_id for _, tools in groups for tool in tools)
    if len(grouped_ids) != len(set(grouped_ids)):
        raise ValueError(f"The {domain} hierarchy contains a duplicate tool.")
    configured_ids = {
        tool_id
        for configured_groups in BASIC_TOOL_DOMAIN_GROUP_IDS.values()
        for _, tool_ids in configured_groups
        for tool_id in tool_ids
    }
    if configured_ids != set(by_id):
        raise ValueError(
            "The biological Basic Tools hierarchies must contain every basic public tool."
        )
    return groups


@cache
def basic_tool_domains() -> tuple[tuple[str, tuple[tuple[str, tuple[PublicTool, ...]], ...]], ...]:
    """Return both Basic Tools biological groups in their stable display order."""
    return tuple((domain, basic_tool_groups(domain)) for domain in BASIC_TOOL_DOMAINS)


def canonical_basic_tool_label(label: str) -> str:
    """Map a retained session's legacy label to the current public wording."""
    value = str(label or "")
    return LEGACY_BASIC_TOOL_LABELS.get(value, value)


@cache
def resolve_public_tool_handler(handler_id: str) -> Callable[[], None]:
    target = HANDLER_IMPORTS.get(handler_id)
    if target is None:
        raise KeyError(f"Unknown public tool handler: {handler_id}")
    module_name, function_name = target.split(":", 1)
    function = getattr(importlib.import_module(module_name), function_name)
    if not callable(function):
        raise TypeError(f"Public tool handler is not callable: {handler_id}")
    return function
