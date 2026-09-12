"""Shared ORF settings, selection, evidence, visualization and exports."""

from __future__ import annotations

import pandas as pd
from cloneone.ui.i18n import st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.services.orf_analysis import (
    OrfSettings,
    SequenceClass,
    StartCodonPolicy,
    genetic_code_choices,
)
from cloneone.services.project_results import fasta_record_text
from cloneone.services.sequence_operations import reverse_complement_iupac


def render_orf_settings(
    *,
    key_prefix: str,
    allow_partial_orfs: bool = True,
    section_title: str = "2. ORF analysis settings",
) -> OrfSettings:
    class_key = f"{key_prefix}_sequence_class_v2139"
    code_key = f"{key_prefix}_genetic_code_v2139"
    policy_key = f"{key_prefix}_start_policy_v2139"
    length_key = f"{key_prefix}_minimum_length_v2139"
    partial_key = f"{key_prefix}_include_partial_v2139"
    with st.container(border=True):
        st.markdown(f"### {section_title}")
        class_col, code_col = st.columns(2)
        with class_col:
            sequence_class = st.selectbox(
                "Sequence type",
                tuple(item.value for item in SequenceClass if item is not SequenceClass.UNRESOLVED),
                index=None if class_key in st.session_state else 0,
                key=class_key,
                help="Auto-detect uses reliable source annotations/metadata, not sequence composition alone.",
            )
        choices = genetic_code_choices()
        table_ids = tuple(choices)
        default_code_index = table_ids.index(11) if 11 in table_ids else 0
        with code_col:
            genetic_code = st.selectbox(
                "NCBI genetic code",
                table_ids,
                index=None if code_key in st.session_state else default_code_index,
                format_func=lambda table_id: choices[table_id],
                key=code_key,
            )
        setting_columns = st.columns(3 if allow_partial_orfs else 2)
        start_col, length_col = setting_columns[:2]
        with start_col:
            start_policy = st.selectbox(
                "Start codons",
                tuple(item.value for item in StartCodonPolicy),
                index=None if policy_key in st.session_state else 1,
                key=policy_key,
            )
        with length_col:
            length_arguments = {} if length_key in st.session_state else {"value": 1}
            minimum_length = st.number_input(
                "Minimum protein length (aa)",
                min_value=1,
                max_value=100_000,
                step=1,
                key=length_key,
                help="Length contributes to ranking, but short ORFs remain available at the default of 1 aa.",
                **length_arguments,
            )
        include_partial = False
        if allow_partial_orfs:
            with setting_columns[2]:
                partial_arguments = {} if partial_key in st.session_state else {"value": True}
                include_partial = st.checkbox(
                    "Include partial ORFs",
                    key=partial_key,
                    **partial_arguments,
                )
        st.caption(
            "ORF boundaries are direct sequence calculations. Candidate ranking is a transparent "
            "heuristic and does not confirm that an ORF is an expressed gene."
        )
    return OrfSettings(
        sequence_class=sequence_class,
        genetic_code=int(genetic_code),
        start_codon_policy=start_policy,
        minimum_protein_length=int(minimum_length),
        include_partial_orfs=bool(include_partial),
    )


def candidate_label(candidate: dict) -> str:
    start = candidate.get("start_codon") or "partial"
    stop = candidate.get("stop_codon") or "partial"
    if candidate.get("start_complete") and candidate.get("stop_complete"):
        return (
            f"#{candidate['rank']} · {candidate['frame']} · "
            f"{candidate['ui_start']:,}–{candidate['ui_end']:,} · "
            f"Methionine start → {stop} stop codon"
        )
    return (
        f"#{candidate['rank']} · {candidate['frame']} · "
        f"{candidate['ui_start']:,}–{candidate['ui_end']:,} · "
        f"{candidate['protein_length_aa']:,} aa · {candidate['status']} · {start}→{stop}"
    )


def render_candidate_table(
    envelope: ResultEnvelope,
    *,
    complete_only: bool = False,
    translation_mode: bool = False,
    show_protein_length: bool = True,
) -> None:
    rows = envelope.results.get("candidates", [])
    if complete_only:
        rows = [
            item
            for item in rows
            if item.get("start_complete") and item.get("stop_complete")
        ]
    if translation_mode:
        table_rows = [
            {
                "Frame": item["frame"],
                "Strand": "+" if item["strand"] == 1 else "−",
                "CDS coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                "CDS length (nt)": item["cds_length_nt"],
                "Translation": "Methionine start → stop codon",
                "Status": item["status"],
            }
            for item in rows
        ]
    else:
        table_rows = [
            {
                "Rank": item["rank"],
                "Candidate": item["candidate_id"],
                "Strand": "+" if item["strand"] == 1 else "−",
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
    st.dataframe(
        pd.DataFrame(table_rows),
        width="stretch",
        hide_index=True,
    )


def six_frame_translation_rows(envelope: ResultEnvelope) -> list[dict]:
    """Return one display row for every reading frame in Translate.

    A frame without a complete CDS is deliberately retained as a ``none
    identified`` row.  This keeps the six-frame comparison literal and avoids
    implying that an absent row was not examined.
    """
    frame_order = tuple(
        row.get("frame")
        for row in envelope.results.get("six_frames", [])
        if row.get("frame")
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
            coordinates = "; ".join(
                f"{item['ui_start']}–{item['ui_end']}" for item in candidates
            )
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


def render_six_frame_translation_table(envelope: ResultEnvelope) -> None:
    """Render the complete six-frame Translate comparison without protein output."""
    st.dataframe(
        pd.DataFrame(six_frame_translation_rows(envelope)),
        width="stretch",
        hide_index=True,
    )


def render_candidate_selector(
    envelope: ResultEnvelope,
    *,
    key_prefix: str,
    default_candidate_id: str | None = None,
    complete_only: bool = False,
    selection_label: str = "Selected ORF candidate",
) -> dict | None:
    candidates = envelope.results.get("candidates", [])
    if complete_only:
        candidates = [
            candidate
            for candidate in candidates
            if candidate.get("start_complete") and candidate.get("stop_complete")
        ]
    if not candidates:
        return None
    ids = [candidate["candidate_id"] for candidate in candidates]
    labels = {candidate["candidate_id"]: candidate_label(candidate) for candidate in candidates}
    state_key = f"{key_prefix}_candidate"
    preferred_id = default_candidate_id if default_candidate_id in ids else ids[0]
    if st.session_state.get(state_key) not in ids:
        st.session_state[state_key] = preferred_id
    selected_id = st.selectbox(
        selection_label,
        ids,
        index=ids.index(preferred_id),
        format_func=lambda candidate_id: labels[candidate_id],
        key=state_key,
        help="The top-ranked candidate is selected initially. You may select any other ORF manually.",
    )
    return next(candidate for candidate in candidates if candidate["candidate_id"] == selected_id)


def _sequence_context(document: SequenceDocument, candidate: dict, flank: int = 60) -> dict[str, str]:
    oriented = (
        document.sequence
        if candidate["strand"] == 1
        else reverse_complement_iupac(document.sequence)
    )
    start = int(candidate["oriented_start"])
    end = int(candidate["oriented_end"])
    stop_start = end - 3 if candidate["stop_complete"] else end
    coding_start = start + 3 if candidate["start_complete"] else start
    return {
        "upstream": oriented[max(0, start - flank):start],
        "start": oriented[start:coding_start],
        "cds": oriented[coding_start:stop_start],
        "stop": oriented[stop_start:end],
        "downstream": oriented[end:min(len(oriented), end + flank)],
    }


def render_sequence_highlight(document: SequenceDocument, candidate: dict) -> None:
    context = _sequence_context(document, candidate)
    st.markdown("#### Sequence highlighting")
    st.caption("Displayed 5′→3′ in the selected ORF orientation; flanks are limited to 60 nt.")
    html = (
        "<div style='font-family:monospace;overflow-wrap:anywhere;line-height:2.1'>"
        f"<span style='color:var(--co-muted,#667085)'>{context['upstream']}</span>"
        f"<span style='background:#90caf9;color:#152739;border-radius:5px;padding:3px'>{context['start']}</span>"
        f"<span style='background:#b7e4c7;color:#152739;border-radius:5px;padding:3px'>{context['cds']}</span>"
        f"<span style='background:#ffcccb;color:#152739;border-radius:5px;padding:3px'>{context['stop']}</span>"
        f"<span style='color:var(--co-muted,#667085)'>{context['downstream']}</span>"
        "</div>"
    )
    st.markdown(html, unsafe_allow_html=True)
    st.caption("Grey: flanks · Blue: start codon · Green: predicted CDS · Red: stop codon")


def render_candidate_details(document: SequenceDocument, candidate: dict) -> None:
    render_candidate_details_configured(document, candidate)


def render_candidate_details_configured(
    document: SequenceDocument,
    candidate: dict,
    *,
    show_protein_metric: bool = True,
    show_sequence: bool = True,
    show_regulatory: bool = True,
    regulatory_feature_terms: tuple[str, ...] | None = None,
) -> None:
    values = [
        ("Rank", candidate["rank"]),
        ("Frame", candidate["frame"]),
        ("Coordinates", f"{candidate['ui_start']}–{candidate['ui_end']}"),
        ("CDS", f"{candidate['cds_length_nt']} nt"),
        ("Status", candidate["status"]),
    ]
    if show_protein_metric:
        values.insert(4, ("Protein", f"{candidate['protein_length_aa']} aa"))
    columns = st.columns(len(values))
    for column, (label, value) in zip(columns, values, strict=True):
        column.metric(label, value)
    st.caption(candidate["evidence_summary"])
    if show_sequence:
        render_sequence_highlight(document, candidate)
    regulatory = [
        item
        for item in candidate.get("regulatory_features", [])
        if item.get("feature")
        and item.get("evidence_label")
        if item.get("start") is not None
        and item.get("end") is not None
        and item.get("ui_start") is not None
        and item.get("ui_end") is not None
        and item.get("strand") in {-1, 1}
        and item.get("evidence_label") != "Not assessable from the supplied sequence"
        and (
            regulatory_feature_terms is None
            or any(
                term.casefold() in str(item.get("feature", "")).casefold()
                for term in regulatory_feature_terms
            )
        )
    ]
    if show_regulatory and regulatory:
        st.markdown("#### Regulatory context")
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "Feature": item["feature"],
                        "Evidence label": item["evidence_label"],
                        "Motif/annotation": item.get("motif", ""),
                        "Coordinates": f"{item['ui_start']}–{item['ui_end']}",
                        "Orientation": "+" if item["strand"] == 1 else "−",
                        "Spacing (nt)": item.get("spacing_nt", ""),
                        "Interpretation": item["note"],
                    }
                    for item in regulatory
                ]
            ),
            width="stretch",
            hide_index=True,
        )
    if candidate.get("annotation_support"):
        st.markdown("#### Source annotation support")
        st.dataframe(
            pd.DataFrame(candidate["annotation_support"]),
            width="stretch",
            hide_index=True,
        )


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
    rows = [
        {field: candidate.get(field) for field in fields}
        for candidate in envelope.results.get("candidates", [])
    ]
    return pd.DataFrame(rows, columns=fields).to_csv(index=False)
