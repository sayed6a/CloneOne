import pytest

from cloneone.desktop.tool_catalog import DESKTOP_ONLY_ROUTES, TOOL_GROUPS, entry_for_route
from cloneone.public_tools import public_tools


def test_group_labels_in_toolbar_order():
    assert [group.label for group in TOOL_GROUPS] == [
        "Sequence",
        "Primers",
        "Digest",
        "Plasmids",
        "Cloning",
        "CRISPR",
        "Eukaryotic",
        "Verify",
        "Guides",
    ]


def test_catalogue_lists_each_tool_once():
    """Twenty tools, each under its own name; an alias is a second way in."""

    entries = [entry for group in TOOL_GROUPS for entry in group.entries]
    routes = [entry.route for entry in entries if not entry.alias]
    labels = [entry.label for entry in entries]
    assert len(routes) == len(set(routes)) == 20
    assert len(labels) == len(set(labels))
    assert "codon-optimization" not in routes
    assert "rna-final-construct-validation" not in routes


def test_goi_optimization_is_its_own_tool_in_the_sequence_group():
    """Designing a gene is sequence work; cloning it is a separate tool."""

    sequence = next(group for group in TOOL_GROUPS if group.key == "sequence")
    entry = next(item for item in sequence.entries if item.key == "goi_optimization")
    assert entry.route == "goi-optimization"
    assert not entry.alias
    assert entry_for_route("goi-optimization").label == "GOI Optimization"
    cloning = next(group for group in TOOL_GROUPS if group.key == "cloning")
    assert "goi-optimization" not in [item.route for item in cloning.entries]


def test_rna_optimization_is_its_own_tool_in_the_sequence_group():
    """Preparing the RNA cassette is sequence work; cloning it is RNA CDS."""

    sequence = next(group for group in TOOL_GROUPS if group.key == "sequence")
    entry = next(item for item in sequence.entries if item.key == "rna_optimization")
    assert entry.route == "rna-optimization"
    assert not entry.alias
    assert entry_for_route("rna-optimization").label == "RNA Gene Optimization"
    cloning = next(group for group in TOOL_GROUPS if group.key == "cloning")
    assert [item.label for item in cloning.entries] == ["Protein CDS", "RNA CDS"]


def test_both_expression_tools_list_their_cloning_strategies():
    from cloneone.desktop.tool_catalog import CLONING_METHODS

    cloning = next(group for group in TOOL_GROUPS if group.key == "cloning")
    assert [entry.methods for entry in cloning.entries] == [CLONING_METHODS, CLONING_METHODS]
    assert "Restriction cloning" in CLONING_METHODS
    assert "Golden Gate" in CLONING_METHODS


def test_routes_exist_on_the_web_or_are_desktop_only():
    web = {tool.slug for tool in public_tools()}
    for group in TOOL_GROUPS:
        for entry in group.entries:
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
    )


def test_entry_for_route():
    entry = entry_for_route("primer-design")
    assert (entry.label, entry.handler) == ("Design Primers", "primer_design")
    assert entry_for_route("cds-expression-cloning").handler == "workbench:cds"
    with pytest.raises(KeyError):
        entry_for_route("codon-optimization")
