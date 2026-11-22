"""The toolbar: six sections, the groups in each, and the tools in each group.

A group is one button on the toolbar. Its entries are what its menu offers,
and an entry may itself be a menu — "GOI Optimization ▸ Prokaryotic
expression ▸ CDS (protein)" — so the bench's own order survives into the
interface. Every tool appears exactly once under its own name; an alias is a
second way into a tool that is named elsewhere.

An entry with ``ready=False`` is a place kept in the interface for a tool that
has not been built yet. It opens a screen that says so, and nothing else.

This module has no Qt import, because the Streamlit engine reads it too.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field


@dataclass(frozen=True)
class ToolEntry:
    key: str
    label: str
    route: str = ""
    handler: str = ""
    # A cloning tool lists its strategies, so the toolbar can open the tool
    # straight on the one the person means.
    methods: tuple[str, ...] = ()
    # A second way into a tool that already appears in another group. The
    # tool keeps its own name wherever its results are recorded.
    alias: bool = False
    # What this entry opens into, where it is a menu rather than a tool.
    children: tuple[ToolEntry, ...] = field(default_factory=tuple)
    # False: the place is kept in the interface, the tool is not built yet.
    ready: bool = True

    @property
    def is_menu(self) -> bool:
        return bool(self.children)

    def leaves(self) -> Iterator[ToolEntry]:
        """This entry, or every tool inside it where it is a menu."""

        if self.children:
            for child in self.children:
                yield from child.leaves()
        else:
            yield self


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


@dataclass(frozen=True)
class ToolSection:
    """One run of toolbar buttons, separated from the next by a dotted line."""

    key: str
    label: str
    groups: tuple[ToolGroup, ...]


# -- the groups -------------------------------------------------------------

SEQUENCE = ToolGroup(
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
            "sequence_alignment", "Sequence Alignment", "sequence-alignment", "sequence_alignment"
        ),
        ToolEntry("gc_calculator", "Sequence GC Calculator", "gc-calculator", "gc_calculator"),
    ),
)

PLASMIDS = ToolGroup(
    "plasmids",
    "Plasmids",
    (
        ToolEntry("plasmid_design", "Design new", "plasmid-design", "plasmid_design"),
        ToolEntry("plasmid_map", "Illustrate", "plasmid-map", "plasmid_map"),
    ),
)

PRIMERS = ToolGroup(
    "primers",
    "Primers",
    (ToolEntry("primer_design", "Design Primers", "primer-design", "primer_design"),),
)

# Designing the gene comes before cloning it, and the design differs by the
# cell it is going into, so the host leads here and the molecule follows.
GOI_OPTIMIZATION = ToolGroup(
    "goi_optimization",
    "GOI Optimization",
    (
        ToolEntry(
            "goi_prokaryotic",
            "Prokaryotic expression",
            children=(
                ToolEntry(
                    "goi_optimization",
                    "CDS (protein)",
                    "goi-optimization",
                    "workbench:cds",
                ),
                ToolEntry(
                    "rna_optimization",
                    "CDS (RNA)",
                    "rna-optimization",
                    "rna_optimization",
                ),
            ),
        ),
        ToolEntry(
            "goi_eukaryotic",
            "Eukaryotic expression",
            children=(
                ToolEntry(
                    "eukaryotic_sequence_analysis",
                    "Eukaryotic CDS & Transcript Analysis",
                    "eukaryotic-sequence-analysis",
                    "eukaryotic_sequence_analysis",
                ),
            ),
        ),
    ),
)

DIGEST = ToolGroup(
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
)

CLONING = ToolGroup(
    "cloning",
    "Cloning",
    (
        ToolEntry(
            "cds_expression_cloning",
            "CDS (protein)",
            "cds-expression-cloning",
            "workbench:cds",
            methods=CLONING_METHODS,
        ),
        ToolEntry(
            "rna_expression_cloning",
            "CDS (RNA)",
            "rna-expression-cloning",
            "rna_expression_cloning",
            methods=CLONING_METHODS,
        ),
    ),
)

CONSTRUCT_ANNOTATION = ToolGroup(
    "construct_annotation",
    "Construct Annotation",
    (
        ToolEntry(
            "annotation_prokaryotic",
            "Prokaryotic expression",
            children=(
                ToolEntry(
                    "final_construct_annotation",
                    "Final Construct Annotation",
                    "final-construct-annotation",
                    "construct_annotation",
                ),
            ),
        ),
        ToolEntry(
            "annotation_eukaryotic",
            "Eukaryotic expression",
            children=(
                ToolEntry(
                    "eukaryotic_cassette_validator",
                    "Eukaryotic Expression Cassette Validator",
                    "eukaryotic-cassette-validator",
                    "eukaryotic_cassette_validator",
                ),
            ),
        ),
    ),
)

VERIFY = ToolGroup(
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
)

PROTEIN_ANALYSIS = ToolGroup(
    "protein_analysis",
    "Protein Analysis",
    (
        ToolEntry(
            "protein_sequence_analysis",
            "Sequence analysis",
            children=(
                ToolEntry(
                    "protein_analysis",
                    "Protein Sequence Analysis",
                    "protein-analysis",
                    "protein_analysis",
                ),
            ),
        ),
        ToolEntry(
            "protein_expression_analysis",
            "Expression analysis",
            children=(
                ToolEntry(
                    "protein_expression_prokaryotic",
                    "Prokaryotic",
                    children=(
                        ToolEntry(
                            "prokaryotic_expression_analysis",
                            "Prokaryotic Expression Analysis",
                            "prokaryotic-expression-analysis",
                            "prokaryotic_expression",
                        ),
                    ),
                ),
                ToolEntry(
                    "protein_expression_eukaryotic",
                    "Eukaryotic",
                    children=(
                        ToolEntry(
                            "protein_targeting",
                            "Protein Targeting & Secretion Analysis",
                            "protein-targeting",
                            "protein_targeting",
                        ),
                    ),
                ),
            ),
        ),
    ),
)

RNA_ANALYSIS = ToolGroup(
    "rna_analysis",
    "RNA Analysis",
    (ToolEntry("rna_analysis", "RNA Analysis", "rna-analysis", "rna_analysis"),),
)

CRISPR = ToolGroup(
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
)

LAMBDA_RED = ToolGroup(
    "lambda_red",
    "Lambda Red",
    (ToolEntry("lambda_red", "Lambda Red Recombineering", "lambda-red"),),
)

GUIDES = ToolGroup(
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
)


# -- the sections of the toolbar --------------------------------------------
# The first section of the toolbar is the file actions, which are not tools
# and are built by the window itself; these are the five that follow it.

TOOL_SECTIONS: tuple[ToolSection, ...] = (
    ToolSection("basics", "Sequence work", (SEQUENCE, PLASMIDS, PRIMERS)),
    ToolSection(
        "cloning",
        "Cloning",
        (GOI_OPTIMIZATION, DIGEST, CLONING, CONSTRUCT_ANNOTATION, VERIFY),
    ),
    ToolSection("analysis", "Protein and RNA analysis", (PROTEIN_ANALYSIS, RNA_ANALYSIS)),
    ToolSection("advanced", "Advanced genetic engineering", (CRISPR, LAMBDA_RED)),
    ToolSection("help", "Guides and help", (GUIDES,)),
)

TOOL_GROUPS: tuple[ToolGroup, ...] = tuple(
    group for section in TOOL_SECTIONS for group in section.groups
)

DESKTOP_ONLY_ROUTES = (
    "cds-expression-cloning",
    "goi-optimization",
    "rna-optimization",
    "sequenced-construct-validation",
    "guide-cloning-strategy",
    "guide-genome-integration",
    "guide-crispr-systems",
    # Built for the desktop app in the November 2026 slices; these have
    # no counterpart in the web pages.
    "sequence-alignment",
    "gc-calculator",
    "final-construct-annotation",
    "prokaryotic-expression-analysis",
    "rna-analysis",
    "lambda-red",
)

PLANNED_ROUTES = tuple(
    entry.route
    for section in TOOL_SECTIONS
    for group in section.groups
    for parent in group.entries
    for entry in parent.leaves()
    if not entry.ready
)


def all_entries() -> tuple[ToolEntry, ...]:
    """Every tool in the toolbar, menus opened out, in the order shown."""

    return tuple(
        leaf for group in TOOL_GROUPS for entry in group.entries for leaf in entry.leaves()
    )


def ready_entries() -> tuple[ToolEntry, ...]:
    """Every tool that is built, under its own name."""

    return tuple(entry for entry in all_entries() if entry.ready and not entry.alias)


def entry_for_route(route: str) -> ToolEntry:
    """The tool a route belongs to, under its own name rather than an alias."""

    for entry in all_entries():
        if entry.route == route and not entry.alias:
            return entry
    raise KeyError(f"No desktop tool uses the route {route!r}.")
