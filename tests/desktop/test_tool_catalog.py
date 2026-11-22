import pytest

from cloneone.desktop.tool_catalog import (
    DESKTOP_ONLY_ROUTES,
    PLANNED_ROUTES,
    TOOL_GROUPS,
    TOOL_SECTIONS,
    all_entries,
    entry_for_route,
    ready_entries,
)
from cloneone.public_tools import public_tools


def test_the_toolbar_has_six_sections():
    """The file actions, then these five, parted by dotted lines."""

    assert [section.key for section in TOOL_SECTIONS] == [
        "basics",
        "cloning",
        "analysis",
        "advanced",
        "help",
    ]
    assert [[group.label for group in section.groups] for section in TOOL_SECTIONS] == [
        ["Sequence", "Plasmids", "Primers"],
        ["GOI Optimization", "Digest", "Cloning", "Construct Annotation", "Verify"],
        ["Protein Analysis", "RNA Analysis"],
        ["CRISPR", "Lambda Red"],
        ["Guides"],
    ]


def test_gene_design_is_grouped_by_the_cell_it_is_for():
    """GOI Optimization ▸ Prokaryotic expression ▸ CDS (protein)."""

    group = next(g for g in TOOL_GROUPS if g.key == "goi_optimization")
    assert [entry.label for entry in group.entries] == [
        "Prokaryotic expression",
        "Eukaryotic expression",
    ]
    prokaryotic, eukaryotic = group.entries
    assert [child.route for child in prokaryotic.children] == [
        "goi-optimization",
        "rna-optimization",
    ]
    assert [child.label for child in prokaryotic.children] == ["CDS (protein)", "CDS (RNA)"]
    assert [child.route for child in eukaryotic.children] == ["eukaryotic-sequence-analysis"]


def test_protein_analysis_separates_the_sequence_from_its_expression():
    group = next(g for g in TOOL_GROUPS if g.key == "protein_analysis")
    assert [entry.label for entry in group.entries] == ["Sequence analysis", "Expression analysis"]
    sequence, expression = group.entries
    assert [child.route for child in sequence.children] == ["protein-analysis"]
    assert [child.label for child in expression.children] == ["Prokaryotic", "Eukaryotic"]
    eukaryotic = expression.children[1]
    assert [child.route for child in eukaryotic.children] == ["protein-targeting"]


def test_the_construct_is_annotated_by_the_cell_it_is_for():
    group = next(g for g in TOOL_GROUPS if g.key == "construct_annotation")
    assert [entry.label for entry in group.entries] == [
        "Prokaryotic expression",
        "Eukaryotic expression",
    ]
    assert [child.route for child in group.entries[1].children] == ["eukaryotic-cassette-validator"]


def test_the_cloning_tools_are_named_for_what_they_clone():
    cloning = next(g for g in TOOL_GROUPS if g.key == "cloning")
    assert [entry.label for entry in cloning.entries] == ["CDS (protein)", "CDS (RNA)"]


def test_both_expression_tools_list_their_cloning_strategies():
    from cloneone.desktop.tool_catalog import CLONING_METHODS

    cloning = next(group for group in TOOL_GROUPS if group.key == "cloning")
    assert [entry.methods for entry in cloning.entries] == [CLONING_METHODS, CLONING_METHODS]
    assert "Restriction cloning" in CLONING_METHODS
    assert "Golden Gate" in CLONING_METHODS


def test_catalogue_lists_each_tool_once():
    """Every tool under its own route; an alias is a second way in."""

    routes = [entry.route for entry in all_entries() if not entry.alias]
    assert len(routes) == len(set(routes))
    assert len(ready_entries()) == 26
    assert "codon-optimization" not in routes
    assert "rna-final-construct-validation" not in routes


def test_every_place_kept_in_the_toolbar_is_now_built():
    """The six tools planned in November 2026 are all behind their routes."""

    assert PLANNED_ROUTES == ()
    for built in (
        "final-construct-annotation",
        "gc-calculator",
        "sequence-alignment",
        "rna-analysis",
        "prokaryotic-expression-analysis",
        "lambda-red",
    ):
        assert entry_for_route(built).ready
        assert built in DESKTOP_ONLY_ROUTES
    for route in PLANNED_ROUTES:  # pragma: no cover - nothing is planned now
        assert not entry_for_route(route).ready


def test_routes_exist_on_the_web_or_are_desktop_only():
    web = {tool.slug for tool in public_tools()}
    for entry in all_entries():
        assert entry.route in web or entry.route in DESKTOP_ONLY_ROUTES


def test_desktop_only_routes():
    assert DESKTOP_ONLY_ROUTES == (
        "cds-expression-cloning",
        "goi-optimization",
        "rna-optimization",
        "sequenced-construct-validation",
        "guide-cloning-strategy",
        "guide-genome-integration",
        "guide-crispr-systems",
        "sequence-alignment",
        "gc-calculator",
        "final-construct-annotation",
        "prokaryotic-expression-analysis",
        "rna-analysis",
        "lambda-red",
    )


def test_entry_for_route():
    entry = entry_for_route("primer-design")
    assert (entry.label, entry.handler) == ("Design Primers", "primer_design")
    assert entry_for_route("cds-expression-cloning").handler == "workbench:cds"
    with pytest.raises(KeyError):
        entry_for_route("codon-optimization")
