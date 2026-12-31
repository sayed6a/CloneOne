"""The tables and wording Sequenced Construct Validation shows.

No Streamlit and no Qt: the workbench page and CloneOne for Mac's validation
screen both call these, so the columns, the order and the wording cannot
drift. Alignment, coverage, clone calling and the exports stay in
``sanger_tools``, ``alignment_tools``, ``verification_export_tools`` and the
mutation modules.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

VERIFICATION_MODES = (
    "Multiple Sanger FASTA reads",
    "AB1 chromatograms",
    "Whole-plasmid sequencing / assembly",
    "Raw FASTQ (advanced)",
)
READ_EXTENSIONS = (".fasta", ".fa", ".fas", ".fna", ".fastq", ".fq", ".ab1", ".abi")
BOTH_ORIENTATIONS = "Reads are automatically tested in forward and reverse-complement orientations."
WHOLE_PLASMID_NOTE = (
    "The annotated final cloned vector is used as the expected reference. CloneOne anchors the "
    "sequenced assembly to the vector backbone first, evaluates the GOI separately, and then "
    "confirms the complete construct."
)
VALIDATION_METHOD_NOTE = (
    "Reads are trimmed, oriented and compared against the supplied reference using deterministic "
    "local alignment and coverage calculations. Thresholds and calls require review against the "
    "original data."
)
NO_GOI_ANNOTATION = (
    "No CDS/gene feature metadata was found. The whole vector can still be compared, but "
    "backbone-versus-GOI confirmation needs a GOI annotation."
)
NO_CODING_DIFFERENCE = "No coding-sequence differences detected in the selected CDS."
NO_CONFLICT = "No consensus differences or read conflicts detected for this clone."
ASSEMBLY_PASS = "PASS — the sequenced vector matches the expected final cloned vector."  # nosec B105
ASSEMBLY_DIFFERS = "Differences were detected between the sequenced vector and expected construct."
PACKAGE_NOTE = (
    "The package is generated automatically and contains the PDF report, CSV summary, project "
    "JSON, and expected-construct FASTA."
)


def fastq_note(version: str) -> str:
    """Why raw FASTQ is secondary in this release."""

    return (
        f"Raw FASTQ processing is intentionally secondary in CloneOne {version}. "
        "The recommended routine cloning workflow is Sanger FASTA alignment or direct "
        "whole-plasmid assembly comparison."
    )


def read_alignment_rows(
    alignments: Sequence[Any], clones: Mapping[str, str] | None = None
) -> list[dict[str, Any]]:
    """One row per aligned read: where it sits and how well it matches."""

    from cloneone.legacy.sanger_tools import infer_clone_group

    clones = dict(clones or {})
    return [
        {
            "Read": alignment.name,
            "Clone": clones.get(alignment.name, infer_clone_group(alignment.name)),
            "Orientation": alignment.orientation,
            "Reference start": alignment.ref_start + 1,
            "Reference end": alignment.ref_end,
            "Aligned bases": alignment.aligned_length,
            "Identity %": round(alignment.identity, 3),
            "Mismatches": alignment.mismatches,
            "Gaps": alignment.gaps,
        }
        for alignment in alignments
    ]


def clone_summary_rows(clone_results: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """The verdict for each clone group."""

    return [
        {
            "Clone": result["Clone"],
            "Reads": result["Reads"],
            "Mean identity %": round(result["Mean identity %"], 2),
            "Insert coverage %": round(result["Insert coverage %"], 1),
            "5' junction coverage %": round(result["5' junction coverage %"], 1),
            "3' junction coverage %": round(result["3' junction coverage %"], 1),
            "Confirmed changes": result["Confirmed changes"],
            "Conflicts": result["Conflicts"],
            "Result": result["Result"],
        }
        for result in clone_results
    ]


def clone_verdict_metrics(clone_results: Sequence[Mapping[str, Any]]) -> list[tuple[str, str]]:
    """How many clones passed, warned and failed."""

    counts = {"PASS": 0, "WARNING": 0, "FAIL": 0}  # nosec B105
    for result in clone_results:
        counts[str(result["Result"])] = counts.get(str(result["Result"]), 0) + 1
    return [
        ("PASS", str(counts.get("PASS", 0))),
        ("WARNING", str(counts.get("WARNING", 0))),
        ("FAIL", str(counts.get("FAIL", 0))),
        ("Clone groups", str(len(clone_results))),
    ]


def coverage_metrics(depth: Sequence[int], reads: int) -> list[tuple[str, str]]:
    """How much of the reference the reads cover, and how deeply."""

    values = list(depth or [])
    if not values:
        return [
            ("Reference covered", "0.0%"),
            ("Mean read depth", "0.00x"),
            ("Max depth", "0x"),
            ("Reads", str(reads)),
        ]
    covered = 100.0 * sum(1 for value in values if value > 0) / len(values)
    return [
        ("Reference covered", f"{covered:.1f}%"),
        ("Mean read depth", f"{sum(values) / len(values):.2f}x"),
        ("Max depth", f"{max(values)}x"),
        ("Reads", str(reads)),
    ]


def conflict_rows(conflicts: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """Positions where the reads disagree with the reference or with each other."""

    return [
        {
            "Position": conflict["position"],
            "Reference": conflict["reference"],
            "Consensus": conflict["consensus"],
            "Support": conflict["support"],
            "Depth": conflict["depth"],
            "Fraction": round(conflict["fraction"], 3),
            "Status": conflict["status"],
            "Supporting reads": ", ".join(conflict["supporting_reads"][:5]),
        }
        for conflict in conflicts
    ]


def ab1_quality_metrics(record: Any, summary: Mapping[str, Any]) -> list[tuple[str, str]]:
    """What one chromatogram's base calls and quality look like."""

    return [
        ("Base calls", str(len(record.sequence))),
        ("Mean Q", f"{summary['mean_q']:.1f}"),
        ("Q20 bases", f"{100 * summary['q20_fraction']:.1f}%"),
        ("Q30 bases", f"{100 * summary['q30_fraction']:.1f}%"),
    ]


def reference_component_rows(regions: Any) -> list[dict[str, str]]:
    """What the expected reference is made of, for a whole-plasmid comparison."""

    rows = [
        {
            "Reference component": "Vector backbone",
            "Source": "Final cloned annotated vector",
            "Status": (
                "Identified as sequence outside the GOI region"
                if regions.has_goi
                else "Whole reference used; GOI coordinates unavailable"
            ),
        }
    ]
    if regions.has_goi:
        rows.append(
            {
                "Reference component": regions.goi_name,
                "Source": regions.source,
                "Status": f"{int(regions.goi_start) + 1:,}–{int(regions.goi_end):,} bp",
            }
        )
    return rows


def alignment_preparation_rows(metadata: Mapping[str, Any]) -> list[dict[str, Any]]:
    """How the sequenced vector was oriented before it was compared."""

    return [
        {"Alignment preparation": "Reference source", "Result": "Final cloned annotated vector"},
        {
            "Alignment preparation": "Sequenced orientation",
            "Result": metadata.get("orientation", ""),
        },
        {
            "Alignment preparation": "Circular coordinate rotation",
            "Result": f"{int(metadata.get('circular_rotation_bp', 0)):,} bp",
        },
        {
            "Alignment preparation": "Backbone anchors matched",
            "Result": int(metadata.get("backbone_anchor_matches", 0)),
        },
    ]


def variant_rows(variants: Sequence[Any], limit: int = 1000) -> list[dict[str, Any]]:
    """Every difference between the expected and the sequenced construct."""

    return [
        {
            "Type": variant.type,
            "Reference position": variant.ref_pos_1based,
            "Reference": variant.ref,
            "Sequenced": variant.alt,
        }
        for variant in variants[:limit]
    ]


def read_assignment_rows(reads: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """Which clone each trimmed read belongs to, before any alignment."""

    return [
        {
            "Read": read["Read"],
            "Clone": read["Clone"],
            "Original length": read["Original length"],
            "Trimmed length": read["Trimmed length"],
        }
        for read in reads
    ]
