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
            ),
            ToolEntry(
                "rna_expression_cloning",
                "RNA Expression Cloning",
                "rna-expression-cloning",
                "rna_expression_cloning",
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
    for group in TOOL_GROUPS:
        for entry in group.entries:
            if entry.route == route:
                return entry
    raise KeyError(f"No desktop tool uses the route {route!r}.")
