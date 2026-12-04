"""ORF table rows and export files, shared by the web pages and the Mac app.

These are plain functions over a ResultEnvelope: no user interface, so the
Streamlit pages and the native tool screen produce byte-identical exports.
"""

from __future__ import annotations

import csv
import io

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.services.project_results import fasta_record_text


def candidate_table_rows(
    envelope: ResultEnvelope,
    *,
    complete_only: bool = False,
    translation_mode: bool = False,
    show_protein_length: bool = True,
) -> list[dict]:
    """The candidate table exactly as the tools show it, web and app alike."""
    rows = envelope.results.get("candidates", [])
    if complete_only:
        rows = [item for item in rows if item.get("start_complete") and item.get("stop_complete")]
    if translation_mode:
        return [
            {
                "Frame": item["frame"],
                "Strand": "+" if item["strand"] == 1 else "\u2212",
                "CDS coordinates (1-based)": f"{item['ui_start']}\u2013{item['ui_end']}",
                "CDS length (nt)": item["cds_length_nt"],
                "Translation": "Methionine start \u2192 stop codon",
                "Status": item["status"],
            }
            for item in rows
        ]
    table_rows = [
        {
            "Rank": item["rank"],
            "Candidate": item["candidate_id"],
            "Strand": "+" if item["strand"] == 1 else "\u2212",
            "Frame": item["frame"],
            "Start (1-based)": item["ui_start"],
            "End (1-based)": item["ui_end"],
            "Start codon": item["start_codon"] or "Partial",
            "Stop codon": item["stop_codon"] or "Partial",
            "CDS length (nt)": item["cds_length_nt"],
            "Status": item["status"],
            "Evidence summary": item["evidence_summary"],
        }
        for item in rows
    ]
    if show_protein_length:
        for row, item in zip(table_rows, rows, strict=True):
            row["Protein (aa)"] = item["protein_length_aa"]
    return table_rows


def six_frame_translation_rows(envelope: ResultEnvelope) -> list[dict]:
    """Return one display row for every reading frame in Translate.

    A frame without a complete CDS is deliberately retained as a ``none
    identified`` row.  This keeps the six-frame comparison literal and avoids
    implying that an absent row was not examined.
    """
    frame_order = tuple(
        row.get("frame") for row in envelope.results.get("six_frames", []) if row.get("frame")
    ) or ("+1", "+2", "+3", "-1", "-2", "-3")
    complete_by_frame: dict[str, list[dict]] = {frame: [] for frame in frame_order}
    for candidate in envelope.results.get("candidates", []):
        if not (candidate.get("start_complete") and candidate.get("stop_complete")):
            continue
        complete_by_frame.setdefault(str(candidate.get("frame")), []).append(candidate)

    rows: list[dict] = []
    for frame in frame_order:
        candidates = complete_by_frame.get(frame, [])
        if candidates:
            coordinates = "; ".join(f"{item['ui_start']}–{item['ui_end']}" for item in candidates)
            lengths = "; ".join(str(item["cds_length_nt"]) for item in candidates)
            labels = "; ".join(
                f"Methionine start → {item.get('stop_codon') or 'stop'} stop codon"
                for item in candidates
            )
            rows.append(
                {
                    "Frame": frame,
                    "Complete CDS": len(candidates),
                    "CDS coordinates (1-based)": coordinates,
                    "CDS length (nt)": lengths,
                    "CDS labels": "; ".join(
                        f"CDS {index}: Methionine start → {item.get('stop_codon') or 'stop'} stop codon"
                        for index, item in enumerate(candidates, start=1)
                    ),
                    "Translation label": labels,
                    "Status": "Complete CDS identified",
                }
            )
        else:
            rows.append(
                {
                    "Frame": frame,
                    "Complete CDS": 0,
                    "CDS coordinates (1-based)": "—",
                    "CDS length (nt)": "—",
                    "CDS labels": "—",
                    "Translation label": "No complete methionine-start-to-stop CDS",
                    "Status": "None identified",
                }
            )
    return rows


def candidate_dna_fasta(document: SequenceDocument, candidate: dict) -> str:
    return fasta_record_text(
        candidate["dna_sequence"],
        record_name=f"{document.name}_{candidate['candidate_id']}_DNA",
        molecule_type=MoleculeType.DNA,
        description=(
            f"frame={candidate['frame']} coordinates={candidate['ui_start']}-{candidate['ui_end']} "
            f"status={candidate['status']}"
        ),
    )


def candidate_protein_fasta(document: SequenceDocument, candidate: dict) -> str:
    return fasta_record_text(
        candidate["protein_sequence"],
        record_name=f"{document.name}_{candidate['candidate_id']}_protein",
        molecule_type=MoleculeType.PROTEIN,
        description=f"frame={candidate['frame']} status={candidate['status']}",
    )


def all_six_frame_protein_fasta(document: SequenceDocument, envelope: ResultEnvelope) -> str:
    """Export the six frame translations without adding another analysis report."""
    lines: list[str] = []
    safe_name = str(document.name or "sequence").replace(" ", "_")
    for row in envelope.results.get("six_frames", []):
        sequence = str(row.get("protein_sequence") or "")
        lines.append(
            f">{safe_name}_{row['frame']}_protein frame={row['frame']} "
            f"codons={row.get('codon_count', 0)}"
        )
        lines.extend(sequence[index : index + 80] for index in range(0, len(sequence), 80))
    return "\n".join(lines) + "\n"


def candidate_csv(envelope: ResultEnvelope) -> str:
    fields = (
        "rank",
        "candidate_id",
        "frame",
        "strand",
        "ui_start",
        "ui_end",
        "start_codon",
        "stop_codon",
        "start_complete",
        "stop_complete",
        "cds_length_nt",
        "status",
        "score",
        "evidence_summary",
        "regulatory_features",
    )
    # The dialect is spelled out rather than left to the platform, so that the
    # web pages and the Mac app keep producing the same bytes: a newline ends
    # every row, and a value is quoted only where it has to be.
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
    writer.writerow(fields)
    for candidate in envelope.results.get("candidates", []):
        values = [candidate.get(field) for field in fields]
        writer.writerow(["" if value is None else value for value in values])
    return buffer.getvalue()
