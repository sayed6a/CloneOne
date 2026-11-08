"""The toolbar's tool groups. Each CloneOne tool appears exactly once.

GOI Optimization and Final Construct Validation are steps inside CDS
Expression Cloning, and RNA Final Construct Validation is a step inside RNA
Expression Cloning, so they are not listed again. This module has no Qt
import because the Streamlit engine reads it too.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class ToolEntry:
    key: str
    label: str
    route: str
    handler: str
    # A cloning tool lists its strategies, so the toolbar can open the tool
    # straight on the one the person means.
    methods: tuple[str, ...] = ()
    # A second way into a tool that already appears in another group. The
    # tool keeps its own name wherever its results are recorded.
    alias: bool = False


# The strategies both expression-cloning tools offer, in the order they list
# them. Choosing one here opens the tool with that strategy already selected.
CLONING_METHODS = (
    "Restriction cloning",
    "Gibson Assembly",
    "Golden Gate",
    "Homology / recombination",
)


@dataclass(frozen=True)
class ToolGroup:
    key: str
    label: str
    entries: tuple[ToolEntry, ...]


TOOL_GROUPS: tuple[ToolGroup, ...] = (
    ToolGroup(
        "sequence",
        "Sequence",
        (
            ToolEntry("orf_finder", "ORF Finder", "orf-finder", "orf_finder"),
            ToolEntry("dna_translation", "Translate", "dna-translation", "dna_translation"),
            ToolEntry(
                "reverse_complement",
                "Complement and Reverse",
                "reverse-complement",
                "reverse_complement",
            ),
            ToolEntry(
                "protein_analysis",
                "Protein Sequence Analysis",
                "protein-analysis",
                "protein_analysis",
            ),
            # The same screen as CDS Expression Cloning, opened at its first
            # stage: designing and codon-optimizing a coding sequence.
            ToolEntry(
                "goi_optimization",
                "GOI Optimization",
                "cds-expression-cloning",
                "workbench:cds",
                alias=True,
            ),
        ),
    ),
    ToolGroup(
        "primers",
        "Primers",
        (ToolEntry("primer_design", "Design Primers", "primer-design", "primer_design"),),
    ),
    ToolGroup(
        "digest",
        "Digest",
        (
            ToolEntry(
                "restriction_sites",
                "Find Restriction Sites & Map",
                "restriction-sites",
                "restriction_sites",
            ),
        ),
    ),
    ToolGroup(
        "plasmids",
        "Plasmids",
        (
            ToolEntry(
                "plasmid_map",
                "Illustrate Plasmid/Vector/Multiple CDS",
                "plasmid-map",
                "plasmid_map",
            ),
            ToolEntry(
                "plasmid_design",
                "Design and Generate Plasmid/Vector",
                "plasmid-design",
                "plasmid_design",
            ),
        ),
    ),
    ToolGroup(
        "cloning",
        "Cloning",
        (
            ToolEntry(
                "cds_expression_cloning",
                "CDS Expression Cloning",
                "cds-expression-cloning",
                "workbench:cds",
                methods=CLONING_METHODS,
            ),
            ToolEntry(
                "rna_expression_cloning",
                "RNA Expression Cloning",
                "rna-expression-cloning",
                "rna_expression_cloning",
                methods=CLONING_METHODS,
            ),
        ),
    ),
    ToolGroup(
        "crispr",
        "CRISPR",
        (
            ToolEntry(
                "crispr_guide_finder",
                "CRISPR-Cas Guide RNA and PAM Finder",
                "crispr-guide-finder",
                "crispr_guide_finder",
            ),
        ),
    ),
    ToolGroup(
        "eukaryotic",
        "Eukaryotic",
        (
            ToolEntry(
                "eukaryotic_sequence_analysis",
                "Eukaryotic CDS & Transcript Analysis",
                "eukaryotic-sequence-analysis",
                "eukaryotic_sequence_analysis",
            ),
            ToolEntry(
                "protein_targeting",
                "Protein Targeting & Secretion Analysis",
                "protein-targeting",
                "protein_targeting",
            ),
            ToolEntry(
                "eukaryotic_cassette_validator",
                "Eukaryotic Expression Cassette Validator",
                "eukaryotic-cassette-validator",
                "eukaryotic_cassette_validator",
            ),
        ),
    ),
    ToolGroup(
        "verify",
        "Verify",
        (
            ToolEntry(
                "sequenced_construct_validation",
                "Sequenced Construct Validation",
                "sequenced-construct-validation",
                "workbench:verify",
            ),
        ),
    ),
    ToolGroup(
        "guides",
        "Guides",
        (
            ToolEntry(
                "guide_cloning_strategy",
                "Cloning Strategy",
                "guide-cloning-strategy",
                "guide:cloning_strategy",
            ),
            ToolEntry(
                "guide_genome_integration",
                "Genome Integration",
                "guide-genome-integration",
                "guide:genome_integration",
            ),
            ToolEntry(
                "guide_crispr_systems",
                "CRISPR-Cas Systems",
                "guide-crispr-systems",
                "guide:crispr_systems",
            ),
        ),
    ),
)

DESKTOP_ONLY_ROUTES = (
    "cds-expression-cloning",
    "sequenced-construct-validation",
    "guide-cloning-strategy",
    "guide-genome-integration",
    "guide-crispr-systems",
)


def entry_for_route(route: str) -> ToolEntry:
    """The tool a route belongs to, under its own name rather than an alias."""

    for group in TOOL_GROUPS:
        for entry in group.entries:
            if entry.route == route and not entry.alias:
                return entry
    raise KeyError(f"No desktop tool uses the route {route!r}.")
