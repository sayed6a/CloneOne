"""Shared ORF settings, selection, evidence, visualization and exports."""

from __future__ import annotations

import json

import pandas as pd
import streamlit as st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.services.orf_analysis import (
    OrfSettings,
    SequenceClass,
    StartCodonPolicy,
    genetic_code_choices,
)
from cloneone.services.project_results import fasta_record_text
from cloneone.services.sequence_operations import reverse_complement_iupac
from cloneone.ui.project_actions import save_sequence_to_active_project


def render_orf_settings(*, key_prefix: str) -> OrfSettings:
    class_key = f"{key_prefix}_sequence_class_v2139"
    code_key = f"{key_prefix}_genetic_code_v2139"
    policy_key = f"{key_prefix}_start_policy_v2139"
    length_key = f"{key_prefix}_minimum_length_v2139"
    partial_key = f"{key_prefix}_include_partial_v2139"
    with st.container(border=True):
        st.markdown("### 2. ORF analysis settings")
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
        start_col, length_col, partial_col = st.columns(3)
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
        with partial_col:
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
    return (
        f"#{candidate['rank']} · {candidate['frame']} · "
        f"{candidate['ui_start']:,}–{candidate['ui_end']:,} · "
        f"{candidate['protein_length_aa']:,} aa · {candidate['status']} · {start}→{stop}"
    )


def render_candidate_table(envelope: ResultEnvelope) -> None:
    rows = envelope.results.get("candidates", [])
    st.dataframe(
        pd.DataFrame(
            [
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
                    "Protein (aa)": item["protein_length_aa"],
                    "Status": item["status"],
                    "Evidence summary": item["evidence_summary"],
                }
                for item in rows
            ]
        ),
        width="stretch",
        hide_index=True,
    )


def render_candidate_selector(
    envelope: ResultEnvelope,
    *,
    key_prefix: str,
    default_candidate_id: str | None = None,
) -> dict | None:
    candidates = envelope.results.get("candidates", [])
    if not candidates:
        return None
    ids = [candidate["candidate_id"] for candidate in candidates]
    labels = {candidate["candidate_id"]: candidate_label(candidate) for candidate in candidates}
    state_key = f"{key_prefix}_candidate"
    preferred_id = default_candidate_id if default_candidate_id in ids else ids[0]
    if st.session_state.get(state_key) not in ids:
        st.session_state[state_key] = preferred_id
    selected_id = st.selectbox(
        "Selected ORF candidate",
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
        f"<span style='color:#667085'>{context['upstream']}</span>"
        f"<span style='background:#90caf9;border-radius:5px;padding:3px'>{context['start']}</span>"
        f"<span style='background:#b7e4c7;border-radius:5px;padding:3px'>{context['cds']}</span>"
        f"<span style='background:#ffcccb;border-radius:5px;padding:3px'>{context['stop']}</span>"
        f"<span style='color:#667085'>{context['downstream']}</span>"
        "</div>"
    )
    st.markdown(html, unsafe_allow_html=True)
    st.caption("Grey: flanks · Blue: start codon · Green: predicted CDS · Red: stop codon")


def render_candidate_details(document: SequenceDocument, candidate: dict) -> None:
    columns = st.columns(6)
    values = (
        ("Rank", candidate["rank"]),
        ("Frame", candidate["frame"]),
        ("Coordinates", f"{candidate['ui_start']}–{candidate['ui_end']}"),
        ("CDS", f"{candidate['cds_length_nt']} nt"),
        ("Protein", f"{candidate['protein_length_aa']} aa"),
        ("Status", candidate["status"]),
    )
    for column, (label, value) in zip(columns, values, strict=True):
        column.metric(label, value)
    st.caption(candidate["evidence_summary"])
    render_sequence_highlight(document, candidate)
    regulatory = candidate.get("regulatory_features", [])
    if regulatory:
        st.markdown("#### Regulatory context")
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "Feature": item["feature"],
                        "Evidence label": item["evidence_label"],
                        "Motif/annotation": item.get("motif", ""),
                        "Coordinates": (
                            f"{item['ui_start']}–{item['ui_end']}"
                            if "ui_start" in item
                            else "Not assigned"
                        ),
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


def render_six_frames(envelope: ResultEnvelope, *, key_prefix: str) -> None:
    if not st.checkbox("Show all six frames", key=f"{key_prefix}_show_six_frames"):
        return
    rows = envelope.results["six_frames"]
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Frame": row["frame"],
                    "Codons": row["codon_count"],
                    "Ambiguous codons": row["ambiguous_codon_count"],
                    "Translation": row["protein_sequence"],
                }
                for row in rows
            ]
        ),
        width="stretch",
        hide_index=True,
    )
    for row in rows:
        with st.expander(f"Frame {row['frame']} — full translation", expanded=False):
            st.code(row["protein_sequence"], language=None, wrap_lines=True)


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


def analysis_json(envelope: ResultEnvelope) -> str:
    return json.dumps(envelope.to_dict(), indent=2) + "\n"


def candidate_csv(envelope: ResultEnvelope) -> str:
    return pd.DataFrame(envelope.results.get("candidates", [])).to_csv(index=False)


def save_candidate_sequence(
    document: SequenceDocument,
    candidate: dict,
    *,
    molecule_type: MoleculeType,
) -> tuple[str, str]:
    if molecule_type is MoleculeType.DNA:
        sequence = candidate["dna_sequence"]
        suffix = "DNA"
    else:
        sequence = candidate["protein_sequence"]
        suffix = "protein"
    project, path = save_sequence_to_active_project(
        filename=f"{document.name}_{candidate['candidate_id']}_{suffix}",
        sequence=sequence,
        record_name=f"{document.name}_{candidate['candidate_id']}_{suffix}",
        molecule_type=molecule_type,
        description=(
            f"CloneOne frame {candidate['frame']}; source coordinates "
            f"{candidate['ui_start']}-{candidate['ui_end']} (1-based inclusive)"
        ),
    )
    return project, path.name
