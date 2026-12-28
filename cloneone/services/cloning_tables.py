"""The tables and wording a cloning page shows, for the web and for the Mac app.

No Streamlit and no Qt here: the workbench page and CloneOne for Mac's cloning
screens both call these, so the columns, the order and the wording cannot
drift. Everything scientific stays in ``cloning_workflow_tools``,
``restriction_tools``, ``golden_gate_tools`` and the services they use.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

CLONING_METHODS = (
    "Restriction cloning",
    "Gibson Assembly",
    "Golden Gate",
    "Homology / recombination",
)
RESTRICTION_STEPS = (
    "1 · Strategy & sites",
    "2 · Prepared insert",
    "3 · Digested sequences",
    "4 · Ligation & clone",
)
DIGEST_MODE_LABELS = ("Double enzyme — directional", "Single enzyme — non-directional")
INSERT_ORIENTATION_LABELS = (
    "Forward — reads with the vector's numbering",
    "Reverse — reads against the vector's numbering",
)
INSERT_ORIENTATION_NOTE = (
    "Overlap and Type IIS assembly put the payload wherever it is pointed, so the orientation is "
    "a design choice rather than something the chemistry fixes. Choose reverse where the vector's "
    "expression cassette runs against the vector's own numbering, as every pET vector's does: "
    "there the gene belongs on the lower strand, and inserting it forward would point it away "
    "from the promoter. The supplied sequence is never altered — only the strand it is written "
    "on, and the primers follow. Restriction cloning takes its orientation from the cut ends "
    "instead, so it offers no choice here."
)
GIBSON_LINEARIZATION = ("PCR / sequence-defined opening", "Restriction-enzyme linearization")

CLONING_METHOD_NOTE = (
    "Restriction, Gibson, Golden Gate and homology models are calculated from the supplied "
    "sequences and explicitly selected settings. They are planning aids; verify junctions, "
    "orientation, enzyme conditions and construct identity experimentally."
)
GIBSON_NOTE = (
    "Gibson Assembly is overlap-based and does not intrinsically require restriction sites. A "
    "restriction enzyme is only one optional way to linearize a circular vector."
)
GOLDEN_GATE_NOTE = (
    "This model prepares the vector by inverse PCR with Type IIS adapters. Overhang bases are "
    "added at the two payload boundaries."
)
RECOMBINATION_NOTE = (
    "Homology/recombination starts from a linear targeting construct rather than requiring a "
    "plasmid/vector at the beginning. Homology-arm length and PCR-fragment overlap length are "
    "separate design variables."
)
SOE_OVERLAP_HELP = (
    "This controls the PCR overlap tail only. It is not the biological recombination "
    "homology-arm length."
)
LADDER_NOTE = (
    "CloneOne adds recommended non-editable ladder/clamp bases plus the selected recognition "
    "sites. The ladders support end-proximal digestion and are outside the final restriction-cut "
    "GOI fragment."
)
FIRST_VERIFICATION_PASSED = (
    "First verification passed. The selected vector sites are unique and the original GOI has no "
    "internal copies of the selected sites."
)
SECOND_VERIFICATION_PASSED = (
    "Second verification passed. Vector and prepared GOI carry the expected matching restriction "
    "sites and can proceed to digestion."
)
DIGEST_VIEW_NOTE = (
    "Blue = selected vector fragment; green = digested GOI. The vector is displayed in ligation "
    "orientation, so each matching enzyme/end is vertically aligned with the same-colored GOI end."
)
LIGATION_VIEW_NOTE = "Blue = vector backbone; green = GOI."
INCOMPATIBLE_FRAGMENT = (
    "The selected vector fragment does not have compatible ends for the prepared GOI; choose "
    "another fragment above."
)
SCAN_NOTE = (
    "Detection includes commercially listed enzymes with degenerate recognition sequences and "
    "enzymes that cut outside their recognition site. Those may be detectable here even when they "
    "are not eligible for automatic conventional primer-tail construction."
)
NEXT_STEP_NOTE = (
    "Recommended next step: review and annotate the rough ligated construct in Final Construct "
    "Validation."
)


def restriction_message(message: str) -> str:
    """The plan engine's message, pointed at the choice the person can change."""

    if "requires a compatible assembly workflow" in message:
        head = message.split(" requires", 1)[0]
        return (
            f"{head}: use Type IIS / assembly cloning or choose a conventional restriction enzyme."
        )
    return message


def enzyme_choice_rows(enzymes: Sequence[str]) -> list[dict[str, str]]:
    """What each chosen enzyme is and what ends it leaves."""

    from cloneone.legacy.enzyme_data import ENZYMES

    rows = []
    for name in enzymes:
        meta = ENZYMES[name]
        rows.append(
            {
                "Enzyme": name,
                "Recognition site": meta["site"],
                "Cut": meta["elucidate"],
                "End type": meta["end_type"],
                "Overhang": meta["overhang"]
                or ("blunt" if meta["end_type"] == "blunt" else "sequence-dependent"),
            }
        )
    return rows


def first_verification_rows(check: Any, enzymes: Sequence[str]) -> list[dict[str, Any]]:
    """The vector and the original GOI, counted against what the strategy needs."""

    from cloneone.legacy.enzyme_data import ENZYMES

    return [
        {
            "Molecule": "Vector",
            "Enzyme": name,
            "Site": ENZYMES[name]["site"],
            "Count": check.vector_counts.get(name, 0),
            "Required": "exactly 1",
        }
        for name in enzymes
    ] + [
        {
            "Molecule": "Original GOI",
            "Enzyme": name,
            "Site": ENZYMES[name]["site"],
            "Count": check.insert_counts.get(name, 0),
            "Required": "0 internal sites",
        }
        for name in enzymes
    ]


def second_verification_rows(
    check: Any, enzymes: Sequence[str], *, mode: str
) -> list[dict[str, Any]]:
    """The vector and the prepared GOI, counted after the sites were added."""

    required = "2 terminal copies" if mode == "single" else "exactly 1 terminal site"
    return [
        {
            "Molecule": "Vector",
            "Enzyme": name,
            "Count": check.vector_counts.get(name, 0),
            "Required": "exactly 1",
        }
        for name in enzymes
    ] + [
        {
            "Molecule": "Prepared GOI",
            "Enzyme": name,
            "Count": check.prepared_counts.get(name, 0),
            "Required": required,
        }
        for name in enzymes
    ]


def ladder_rows(
    *,
    left: str,
    right: str,
    left_ladder: str,
    right_ladder: str,
    forward_annealing: str,
    reverse_annealing: str,
    frame_bases: str = "",
) -> list[dict[str, str]]:
    """The two cloning primers CloneOne recommends, part by part.

    ``frame_bases`` sit between the forward primer's site and the gene, where
    the cloning site fuses the gene to something the vector already encodes and
    the two have to share a reading frame. The column is shown either way, so
    an empty cell says plainly that nothing was added.
    """

    from cloneone.legacy.enzyme_data import ENZYMES

    return [
        {
            "Primer": "C-For",
            "Recommended ladder": left_ladder,
            "Restriction enzyme": left,
            "Site": ENZYMES[left]["site"],
            "Frame bases": (frame_bases or "").upper(),
            "GOI annealing region": forward_annealing,
        },
        {
            "Primer": "C-Rev",
            "Recommended ladder": right_ladder,
            "Restriction enzyme": right,
            "Site": ENZYMES[right]["site"],
            "Frame bases": "",
            "GOI annealing region": reverse_annealing,
        },
    ]


def digest_fragment_rows(digest: Any) -> list[dict[str, Any]]:
    """Every vector fragment a digest produced, with what it keeps and whether it is advised."""

    return [
        {
            "Fragment": fragment["id"],
            "Length (bp)": fragment["length"],
            "Start end": fragment["start_enzyme"],
            "End end": fragment["end_enzyme"],
            "Origin evidence": "Yes" if fragment["ori_hits"] else "No",
            "Retained source features": ", ".join(fragment["feature_labels"][:6]) or "—",
            "Recommendation": "Recommended" if fragment["recommended"] else "Alternative",
        }
        for fragment in digest.vector_fragments
    ]


def recombination_fragment_rows(design: Any) -> list[dict[str, Any]]:
    """Where each supplied part sits in a joined targeting construct."""

    return [
        {
            "Fragment": fragment["name"],
            "Start": fragment["start"] + 1,
            "End": fragment["end"],
            "Length (bp)": fragment["length"],
        }
        for fragment in design.fragments
    ]


def vector_input_summary(
    sequence: str, *, name: str, circular: bool, annotations: int
) -> dict[str, Any]:
    """The one-line description of the supplied vector."""

    from cloneone.legacy.sequence_utils import gc_percent

    return {
        "Input": "Vector",
        "Name": name or "vector",
        "Length (bp)": len(sequence),
        "GC (%)": round(gc_percent(sequence), 1),
        "Topology": "Circular" if circular else "Linear",
        "5′ codon": "—",
        "3′ stop": "—",
        "Frame": "—",
        "Annotations": annotations,
    }


def insert_input_summary(
    sequence: str, *, name: str, boundary: Mapping[str, Any] | None, annotations: int
) -> dict[str, Any]:
    """The one-line description of the supplied GOI, with its coding boundaries."""

    from cloneone.legacy.sequence_utils import gc_percent

    return {
        "Input": "GOI",
        "Name": name or "GOI",
        "Length (bp)": len(sequence),
        "GC (%)": round(gc_percent(sequence), 1),
        "Topology": "Linear",
        "5′ codon": (boundary["first_codon"] or "—") if boundary else "Ambiguous",
        "3′ stop": (boundary["terminal_stop"] or "None") if boundary else "Ambiguous",
        "Frame": ("In frame" if boundary["in_frame"] else "Check") if boundary else "—",
        "Annotations": annotations,
    }


def sequence_integrity_notes(boundary: Mapping[str, Any] | None) -> list[str]:
    """What the GOI's own coding boundaries say, in the words both pages use."""

    if boundary is None:
        return [
            "Ambiguous IUPAC bases limit start/stop translation checks; cloning remains available."
        ]
    notes: list[str] = []
    start_label = boundary["first_codon"] or "—"
    stop_label = boundary["terminal_stop"] or "None"
    if not boundary["canonical_start"]:
        if boundary["alternative_start"]:
            notes.append(
                f"GOI starts with {start_label} rather than canonical ATG; verify the "
                "expression-vector context."
            )
        else:
            notes.append(
                "GOI does not begin with ATG; this can be intentional when the vector supplies "
                "an upstream start/fusion."
            )
    if boundary["has_terminal_stop"] and not boundary["in_frame"]:
        notes.append(
            f"The final {stop_label} is out of frame, so it is not offered for stop-codon removal."
        )
    if not boundary["in_frame"]:
        notes.append(
            "GOI length is not divisible by 3; verify whether non-coding prefixes/overhangs are "
            "intentional."
        )
    if boundary["internal_stop_positions"]:
        positions = ", ".join(map(str, boundary["internal_stop_positions"]))
        notes.append(
            f"Internal in-frame stop codon(s) detected near nucleotide position(s): {positions}."
        )
    return notes
