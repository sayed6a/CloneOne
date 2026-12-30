"""Shared sequence input and validation interface for CloneOne Basic Tools."""

from __future__ import annotations

import hashlib

from cloneone.core.contracts import FindingSeverity, SequenceDocument
from cloneone.deployment import (
    MEBIBYTE,
    UPLOAD_RESET_MODE_KEY,
    session_upload_bytes,
    unregister_upload_slot,
    upload_role_limit,
)
from cloneone.desktop_bridge import desktop_mode
from cloneone.legacy.sequence_utils import SEQUENCE_UPLOAD_EXTENSIONS, sequence_orientation_summary
from cloneone.services.sequence_io import (
    parse_pasted_sequences,
    parse_uploaded_sequences,
    rename_sequence_document,
    sequence_metadata,
)
from cloneone.ui.i18n import st
from cloneone.ui.upload_controls import limited_file_uploader

INPUT_DOCS_KEY = "shared_sequence_documents_v2138"
INPUT_SOURCE_KEY = "shared_sequence_source_v2138"
# CloneOne for Mac: the library items behind the shared input, for links and history.
SHARED_INPUT_SLOT = "shared sequence input"
INPUT_CATEGORIES = {
    "Gene of interest / insert — 1 MB": "insert",
    "Plasmid / vector — 1 MB": "plasmid",
    "Genome — 25 MB": "genome",
}


def set_shared_input(documents: list[SequenceDocument], *, source_label: str) -> None:
    st.session_state[INPUT_DOCS_KEY] = documents
    st.session_state[INPUT_SOURCE_KEY] = source_label


def _load_documents(documents: list[SequenceDocument], source_label: str) -> None:
    if not documents:
        raise ValueError("No biological sequence record was found in this input.")
    set_shared_input(documents, source_label=source_label)


def _render_library_source(key_prefix: str, *, accept_multiple_files: bool = False) -> None:
    """CloneOne for Mac: the item a tool was opened with loads once, automatically;
    other inputs come from the library picker. Pasting happens with New sequence."""
    from cloneone.desktop_bridge import note_inputs, open_library_item

    # The web's input category only sets the size limit, and any tool takes a genome
    # once "Genome" is chosen. Library items are already on this Mac, so the largest applies.
    role = "genome"
    handed = st.query_params.get("item")
    handed_key = f"{key_prefix}_desktop_handed_item"
    if handed and st.session_state.get(handed_key) != handed:
        st.session_state[handed_key] = handed
        try:
            upload = open_library_item(handed)
            if len(upload.getvalue()) > upload_role_limit(role):
                raise ValueError(
                    f"{upload.name} is larger than the {upload_role_limit(role) // MEBIBYTE} MB "
                    "limit for this input."
                )
            _load_documents(parse_uploaded_sequences(upload), "Library item")
            note_inputs(st.session_state, [handed], slot=SHARED_INPUT_SLOT)
        except (FileNotFoundError, PermissionError, ValueError) as exc:
            st.error(str(exc))
    uploaded = limited_file_uploader(
        "Upload a sequence file",
        role=role,
        slot=f"{key_prefix}_sequence_upload_v2140",
        type=SEQUENCE_UPLOAD_EXTENSIONS,
        key=f"{key_prefix}_library",
        accept_multiple_files=accept_multiple_files,
        record_inputs=False,
    )
    if st.button(
        "Load library item",
        type="primary",
        width="stretch",
        disabled=not uploaded,
        key=f"{key_prefix}_load_library",
    ):
        try:
            _load_documents(parse_uploaded_sequences(uploaded), "Library item")
        except Exception as exc:  # noqa: BLE001 - parser errors are user-facing validation.
            st.error(str(exc))
        else:
            files = uploaded if isinstance(uploaded, list) else [uploaded]
            note_inputs(
                st.session_state,
                [getattr(file, "library_item_id", "") for file in files],
                slot=SHARED_INPUT_SLOT,
            )


def _render_source_controls(
    key_prefix: str,
    default_category: str,
    accepted_molecule: str | tuple[str, ...],
    *,
    accept_multiple_files: bool = False,
) -> None:
    if desktop_mode():
        _render_library_source(key_prefix, accept_multiple_files=accept_multiple_files)
        return
    category_labels = tuple(INPUT_CATEGORIES)
    requested_role = str(default_category or "insert").strip().lower()
    default_index = next(
        (
            index
            for index, label in enumerate(category_labels)
            if INPUT_CATEGORIES[label] == requested_role
        ),
        0,
    )
    category_label = st.selectbox(
        "Input category",
        category_labels,
        index=default_index,
        key=f"{key_prefix}_input_category_v2140",
        help="The selected category determines the strict per-file and pasted-input limit.",
    )
    role = INPUT_CATEGORIES[category_label]
    # Clear-all rotates the uploader identity but deliberately preserves the
    # user's selected source mode. A stale reset implementation forced this
    # radio to Upload file, leaving the paste controls out of sync.
    reset_requested = bool(st.session_state.pop(UPLOAD_RESET_MODE_KEY, False))
    method_key = f"{key_prefix}_source_method"
    source_options = ("Paste sequence", "Upload file")
    stored_method = st.session_state.get(method_key)
    previous_method = st.session_state.get(f"{key_prefix}_source_method_previous")
    radio_kwargs = {
        "horizontal": True,
        "key": method_key,
    }
    if stored_method not in source_options:
        radio_kwargs["index"] = 0
    method = st.radio("Sequence source", source_options, **radio_kwargs)
    generation_key = f"{key_prefix}_upload_generation"
    generation = int(st.session_state.get(generation_key, 0))
    if reset_requested and method == "Upload file":
        generation += 1
        st.session_state[generation_key] = generation
    if previous_method in source_options and previous_method != method:
        unregister_upload_slot(st.session_state, f"{key_prefix}_sequence_upload_v2140")
        if method == "Paste sequence":
            for key in list(st.session_state):
                if str(key).startswith(f"{key_prefix}_upload_"):
                    st.session_state.pop(key, None)
        else:
            st.session_state.pop(f"{key_prefix}_paste_name", None)
            st.session_state.pop(f"{key_prefix}_paste_text", None)
        generation += 1
        st.session_state[generation_key] = generation
    # Keep this marker separate from the radio widget so a clear-all reset can
    # preserve the selected mode while still removing stale controls when the
    # user subsequently switches modes.
    st.session_state[f"{key_prefix}_source_method_previous"] = method

    if method == "Paste sequence":
        name = "pasted_sequence"
        accepted_values = _accepted_molecule_values(accepted_molecule)
        molecule_label = "/".join(value.upper() for value in accepted_values)
        protein_only = {value.casefold() for value in accepted_values} == {"protein"}
        placeholder = (
            ">protein_name\nMKWVTFISLLFLFSSAYSR"
            if protein_only
            else ">GAPDH [organism=Homo sapiens]\nATGCRYSWKMBDHVN"
            if st.session_state.get("basic_tools_domain_v2190") == "Eukaryotic Analysis"
            else ">fimH [organism=Escherichia coli]\nATGCRYSWKMBDHVN"
        )
        help_text = (
            "Paste a protein FASTA or plain amino-acid sequence. Multi-record FASTA remains selectable."
            if protein_only
            else (
                "A first line beginning with > is treated as FASTA metadata. Spaces, tabs, "
                "line breaks, line numbering, and '-' or '.' gap symbols are ignored. "
                "Unsupported biological symbols are reported."
            )
        )
        pasted = st.text_area(
            f"Paste {molecule_label} sequence or FASTA",
            height=160,
            placeholder=placeholder,
            key=f"{key_prefix}_paste_text",
            help=help_text,
        )
        if st.button(
            "Load pasted sequence",
            type="primary",
            width="stretch",
            key=f"{key_prefix}_load_paste",
        ):
            try:
                pasted_size = len(str(pasted or "").encode("utf-8"))
                role_limit = upload_role_limit(role)
                if pasted_size > role_limit:
                    raise ValueError(
                        f"{category_label.split(' —', 1)[0]} input is limited to "
                        f"{role_limit // MEBIBYTE} MB."
                    )
                _load_documents(parse_pasted_sequences(pasted, name=name), "Pasted sequence")
            except Exception as exc:  # noqa: BLE001 - parser errors are user-facing validation.
                st.error(str(exc))

    else:
        uploaded = limited_file_uploader(
            "Upload a sequence file",
            role=role,
            slot=f"{key_prefix}_sequence_upload_v2140",
            type=SEQUENCE_UPLOAD_EXTENSIONS,
            key=f"{key_prefix}_upload_{generation}",
            accept_multiple_files=accept_multiple_files,
            help=(
                "DNA/protein FASTA, .faa/.pep, GenBank/ApE, GenPept .gp/.gpt, EMBL, "
                "TXT/SEQ and SnapGene .dna. Multi-record or multi-file uploads remain selectable."
            ),
        )
        if st.button(
            "Load uploaded file",
            type="primary",
            width="stretch",
            disabled=uploaded is None,
            key=f"{key_prefix}_load_upload",
        ):
            try:
                _load_documents(parse_uploaded_sequences(uploaded), "Uploaded file")
            except Exception as exc:  # noqa: BLE001 - parser errors are user-facing validation.
                st.error(str(exc))
    used = session_upload_bytes(st.session_state)
    st.caption(
        f"Session upload use: {used / MEBIBYTE:.2f} of 30 MB. "
        "Files are processed in memory and are not saved by CloneOne."
    )


def _render_findings(document: SequenceDocument) -> None:
    for finding in document.findings:
        renderer = {
            FindingSeverity.ERROR: st.error,
            FindingSeverity.WARNING: st.warning,
            FindingSeverity.INFO: st.info,
        }[finding.severity]
        renderer(finding.message)


def _accepted_molecule_values(
    accepted_molecule: str | tuple[str, ...],
) -> tuple[str, ...]:
    values = (
        (accepted_molecule,) if isinstance(accepted_molecule, str) else tuple(accepted_molecule)
    )
    normalized = tuple(str(value).strip() for value in values if str(value).strip())
    return normalized or ("DNA",)


def render_input_identity(document: SequenceDocument, *, key_prefix: str, editable_name: bool = True) -> SequenceDocument:
    """One editable identity panel, also reusable inside legacy DNA controls."""
    metadata = sequence_metadata(document)
    source_identity = hashlib.sha256((document.sequence + "\0" + metadata["original_name"]).encode()).hexdigest()[:16]
    saved_key = key_prefix + "_display_identity_saved"
    saved = st.session_state.get(saved_key)
    if saved and saved[0] == source_identity:
        desired_name = saved[1] if editable_name else document.name
        if document.name != desired_name or metadata["organism"] != saved[2]:
            document = rename_sequence_document(document, desired_name, saved[2])
            metadata = sequence_metadata(document)
    label = document.name + (" — " + metadata["organism"] if metadata["organism"] else "")
    st.literal(label)
    with st.expander("Gene / CDS name and organism", expanded=bool(metadata["needs_name"])):
        with st.form(key_prefix + "_identity_form_" + source_identity):
            name = st.text_input("Gene / CDS display name", value=document.name,
                max_chars=120, key=key_prefix + "_identity_name_" + source_identity,
                placeholder="e.g. GAPDH" if st.session_state.get("basic_tools_domain_v2190") == "Eukaryotic Analysis" else "e.g. fimH") if editable_name else document.name
            organism = st.text_input("Organism / source", value=metadata["organism"],
                max_chars=200, key=key_prefix + "_identity_organism_" + source_identity,
                placeholder="Enter the organism if metadata is unavailable")
            if st.form_submit_button("Use this name and organism"):
                try:
                    document = rename_sequence_document(document, name, organism)
                    st.session_state[saved_key] = (source_identity, name, organism)
                except ValueError as exc:
                    st.error(str(exc))
        st.caption("The chosen name is used in subsequent analysis and reports. Original accession, annotations and uploaded bytes are preserved.")
        if metadata["multiple_genes"]:
            st.info("This record contains several genes. Select the intended CDS in the analysis tool; no single gene is inferred for the whole record.")
    return document


def render_legacy_identity_summary(sequence: str, record: dict | None, *, key_prefix: str,
                                   name: str = "", editable_name: bool = True, rna_context: bool = False) -> dict:
    """Adapt legacy entry fields to the same identity and summary, retaining their APIs."""
    from copy import deepcopy

    from cloneone.services.sequence_io import document_from_legacy_record
    data = deepcopy(record or {"name": name or "pasted_sequence", "features": [], "annotations": {}})
    data.setdefault("sequence", sequence)
    metadata = sequence_metadata(data)
    view = deepcopy(data)
    view["sequence"] = sequence
    document = document_from_legacy_record(view)
    if name.strip():
        document = rename_sequence_document(document, name, metadata["organism"])
    document = render_input_identity(document, key_prefix=key_prefix, editable_name=editable_name)
    render_input_summary(document, rna_context=rna_context)
    data["name"] = document.name
    data["annotations"] = document.annotations
    return data


def render_input_summary(document: SequenceDocument, *, rna_context: bool = False) -> None:
    """Shared display summary; no second parsing or orientation transformation."""
    st.markdown("#### Input summary")
    columns = st.columns(4)
    columns[0].metric("Molecule type", document.molecule_type.value)
    columns[1].metric("Length", f"{document.length:,}")
    nucleotide = document.molecule_type.value in {"DNA", "RNA"}
    sequence = document.sequence.replace("U", "T")
    counted = sum(sequence.count(base) for base in "ACGT") if nucleotide else 0
    gc = 100 * (sequence.count("G") + sequence.count("C")) / counted if counted else None
    columns[2].metric("GC content", f"{gc:.2f}%" if gc is not None else "Not applicable")
    if nucleotide and rna_context:
        columns[3].metric("Orientation", "As supplied (5′→3′)")
        st.caption("RNA transcript orientation follows the selected strand or imported RNA annotation; no CDS start/stop screen is applied.")
        if counted != document.length:
            st.caption("GC excludes unresolved nucleotide symbols.")
    elif nucleotide:
        codes = {str((f.get("qualifiers") or {}).get("transl_table", [11])[0])
                 for f in document.features if str(f.get("type", "")).casefold() == "cds"
                 and isinstance((f.get("qualifiers") or {}).get("transl_table", [11]), (list, tuple))}
        code = int(next(iter(codes))) if len(codes) == 1 and next(iter(codes)).isdigit() else 11
        try:
            cache=st.session_state.setdefault('cloneone_orientation_cache',{})
            signature=(hashlib.sha256(sequence.encode()).hexdigest(),code)
            if signature not in cache:
                if len(cache)>=8: cache.pop(next(iter(cache)))
                cache[signature]=sequence_orientation_summary(sequence, code)
            summary = cache[signature]
            columns[3].metric("Orientation", summary["orientation"])
            st.caption(f"Complete-CDS screen on both strands: ATG/GTG/TTG starts; NCBI translation table {code}. Coordinates and sequence are unchanged.")
            with st.expander("CDS orientation evidence"):
                st.dataframe([{"Strand":strand, "First codon":summary[strand.lower()]["first_codon"],
                    "Last codon":summary[strand.lower()]["last_codon"],
                    "Frame complete":summary[strand.lower()]["in_frame"],
                    "Internal stops":len(summary[strand.lower()]["internal_stop_positions"]),
                    "Unresolved symbols":", ".join(summary[strand.lower()]["unresolved_symbols"])}
                    for strand in ("Forward", "Reverse")], hide_index=True, width="stretch")
                st.caption(summary["limitation"])
        except ValueError as exc:
            columns[3].metric("Orientation", "Unknown")
            st.warning(str(exc))
        if counted != document.length:
            st.caption("GC is calculated over unambiguous A/C/G/T/U bases; unresolved symbols are excluded from its denominator.")
    else:
        columns[3].metric("Orientation", "Not applicable")


def render_shared_sequence_input(
    *,
    key_prefix: str,
    accepted_molecule: str | tuple[str, ...] = "DNA",
    default_category: str = "insert",
    accept_multiple_files: bool = False,
    section_title: str = "1. Sequence input",
    rna_context: bool = False,
) -> SequenceDocument | None:
    """Render the shared input surface and return the explicitly selected record."""
    with st.container(border=True):
        st.markdown(f"### {section_title}")
        _render_source_controls(
            key_prefix,
            default_category,
            accepted_molecule,
            accept_multiple_files=accept_multiple_files,
        )

        documents = st.session_state.get(INPUT_DOCS_KEY, [])
        if not documents:
            st.caption("No sequence is loaded.")
            return None

        selected_index = st.selectbox(
            "Gene / RNA sequence" if rna_context else "Gene / CDS sequence",
            range(len(documents)),
            format_func=lambda i: documents[i].name + (
                " — " + sequence_metadata(documents[i])["organism"]
                if sequence_metadata(documents[i])["organism"] else ""),
            key=f"{key_prefix}_loaded_record",
            help=(
                "Multi-record or multi-file uploads remain separate; select the record to analyse."
            ),
        )
        document = render_input_identity(documents[selected_index], key_prefix=key_prefix)
        if document is not documents[selected_index]:
            documents = list(documents)
            documents[selected_index] = document
            st.session_state[INPUT_DOCS_KEY] = documents
        render_input_summary(document, rna_context=rna_context)
        if document.features:
            st.caption(
                f"{len(document.features)} source annotation(s) preserved in the input record."
            )
        if document.ambiguous_symbols:
            st.caption("Ambiguous symbols: " + ", ".join(document.ambiguous_symbols))
        _render_findings(document)
        accepted_values = _accepted_molecule_values(accepted_molecule)
        accepted_set = {value.casefold() for value in accepted_values}
        if document.molecule_type.value.casefold() not in accepted_set:
            accepted_label = "/".join(value.upper() for value in accepted_values)
            st.error(
                f"This tool accepts {accepted_label} input; "
                f"detected {document.molecule_type.value}."
            )
        return document
