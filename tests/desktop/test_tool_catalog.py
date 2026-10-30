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
    routes = [entry.route for group in TOOL_GROUPS for entry in group.entries]
    labels = [entry.label for group in TOOL_GROUPS for entry in group.entries]
    assert len(routes) == len(set(routes)) == 18
    assert len(labels) == len(set(labels))
    assert "codon-optimization" not in routes
    assert "rna-final-construct-validation" not in routes


def test_routes_exist_on_the_web_or_are_desktop_only():
    web = {tool.slug for tool in public_tools()}
    for group in TOOL_GROUPS:
        for entry in group.entries:
            assert entry.route in web or entry.route in DESKTOP_ONLY_ROUTES


def test_desktop_only_routes():
    assert DESKTOP_ONLY_ROUTES == (
        "cds-expression-cloning",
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
