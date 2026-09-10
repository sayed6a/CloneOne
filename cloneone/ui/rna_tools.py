"""RNA Expression Cloning workflow for CloneOne.

RNA analysis is intentionally not exposed as a standalone Basic Tool. The RNA
workflow resolves input orientation, applies RNA-class-specific expression
rules, finalizes an RNA-encoding DNA cassette, and then reuses CloneOne's
existing cloning engines internally without redirecting the user to the CDS
workflow.
"""

from __future__ import annotations

from copy import deepcopy
import json
import pandas as pd
from cloneone.services.analysis_identity import fingerprint, invalidate_changed
from cloneone.services.feature_coordinates import RNA_FEATURE_TYPES
from cloneone.services.construct_validation import finalize_construct, validate_rna_construct, annotated_genbank
from cloneone.services.scientific_evidence import evidence_rna_features
from cloneone.ui.evidence_controls import evidence_input, folding_controls
from cloneone.security import guarded_operation
from cloneone.ui.i18n import st
import streamlit.components.v1 as st_components

from cloning_tools import gibson_design, golden_gate_design, homology_design
from cloning_workflow_tools import (
    digest_restriction_plan,
    ligate_selected_restriction_fragment,
    prepare_insert_with_restriction_sites,
    restriction_digest_svg,
    restriction_rough_circle_svg,
    selected_fragment_ligation_check,
    validate_restriction_plan,
    verify_prepared_restriction_plan,
)
from enzyme_data import ENZYMES, TYPE_IIS, conventional_site_addition_names
from primer_tools import (
    build_cloning_primer,
    optimize_terminal_annealing_primers,
    primer_annealing_guidance,
    suggest_ladder,
)
from restriction_tools import commercial_site_scan
from sequence_utils import SEQUENCE_UPLOAD_EXTENSIONS, reverse_complement
from visualization import plasmid_svg

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.services.export_branding import branded_download_button
from cloneone.services.rna_analysis import EUKARYOTIC_DOMAIN, PROKARYOTIC_DOMAIN, RNA_DOMAINS, classify_rna_sequence
from cloneone.services.rna_expression import (
    EUKARYOTIC_RNA_HOSTS,
    PROKARYOTIC_RNA_HOSTS,
    RNA_INPUT_ORIENTATIONS,
    RNA_OBJECTIVES,
    RNA_OPTIMIZATION_MODES,
    RNAExpressionRequest,
    assemble_rna_expression_cassette,
    cassette_fasta,
    host_options,
    plan_rna_expression,
    resolve_rna_expression_sequence,
    rna_expression_plan_csv,
)
from cloneone.services.sequence_io import document_from_sequence, parse_uploaded_sequences, parse_pasted_sequences, parse_single_nucleotide_input
from cloneone.ui.sequence_input import INPUT_DOCS_KEY, INPUT_SOURCE_KEY, render_shared_sequence_input, render_input_identity, render_input_summary, render_legacy_identity_summary
from cloneone.ui.upload_controls import limited_file_uploader

RNA_EXPRESSION_TAB = "RNA Expression Cloning"


RNA_CLONE_RESULTS=("rna_clone_result_v131","rna_clone_primers_v131","rna_clone_prepared_insert_v131",
    "rna_clone_prepared_check_v131","rna_clone_digest_v131","rna_clone_selected_vector_fragment_v131")


def _sync_clone(cassette,vector,*settings):
    identity=fingerprint(cassette.sequence,cassette.features,cassette.annotations,vector.sequence,vector.features,vector.topology,settings)
    invalidate_changed(st.session_state,'rna_clone_dependency_signature',identity,exact=RNA_CLONE_RESULTS)
    return identity


def _cached(key, identity, compute):
    value=st.session_state.get(key)
    if not value or value[0]!=identity:
        value=(identity,compute());st.session_state[key]=value
    return value[1]


def _save_construct(result,cassette):
    result=finalize_construct(result,cassette,circular=True)
    result.metadata=dict(result.metadata or {},upstream_fingerprint=st.session_state.get('rna_clone_dependency_signature'))
    st.session_state['rna_clone_result_v131']=result
    metadata=result.metadata or {}
    rows=st.session_state.get('rna_clone_primers_v131',[])
    for key,label in [('vector_forward_primer','Vector inverse forward'),('vector_reverse_primer','Vector inverse reverse')]:
        if metadata.get(key): rows.append({'Primer':label,'Sequence 5′→3′':metadata[key]})
    for key,label in [('payload_preparation','RNA cassette'),('vector_preparation','Vector')]:
        part=metadata.get(key,{})
        for direction in ('forward','reverse'):
            if part.get(direction+'_primer'): rows.append({'Primer':label+' '+direction,'Sequence 5′→3′':part[direction+'_primer']})
    st.session_state['rna_clone_primers_v131']=rows


def _reset_rna_expression() -> None:
    clear_keys(
        st.session_state,
        prefixes=("rna_expression_", "rna_clone_"),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY),
    )


def _expression_class_options(domain: str) -> tuple[str, ...]:
    if domain == PROKARYOTIC_DOMAIN:
        return ("rRNA", "tRNA", "sRNA / ncRNA", "dsRNA", "Other ncRNA / uncertain")
    return ("rRNA", "tRNA", "snRNA", "snoRNA", "miRNA", "lncRNA", "Other ncRNA / uncertain")


def _subtype_options(domain: str, rna_class: str) -> tuple[str, ...]:
    if domain == PROKARYOTIC_DOMAIN:
        return {
            "rRNA": ("16S / SSU rRNA", "23S / LSU rRNA", "5S rRNA", "Other rRNA"),
            "tRNA": ("tRNA", "Initiator tRNA", "Other tRNA"),
            "sRNA / ncRNA": ("Small regulatory RNA", "Antisense RNA", "tmRNA", "Riboswitch / ribozyme", "Other ncRNA"),
            "dsRNA": ("Double-stranded RNA",),
        }.get(rna_class, ("Unresolved ncRNA",))
    return {
        "rRNA": ("18S / SSU rRNA", "5.8S rRNA", "28S / LSU rRNA", "25S / LSU rRNA", "5S rRNA", "Mitochondrial rRNA", "Other rRNA"),
        "tRNA": ("tRNA", "Mitochondrial tRNA", "Other tRNA"),
        "snRNA": ("U1", "U2", "U4", "U5", "U6", "U11", "U12", "U4atac", "U6atac", "Other snRNA"),
        "snoRNA": ("C/D box", "H/ACA box", "Other snoRNA"),
        "miRNA": ("pre-miRNA / miRNA precursor", "Other miRNA"),
        "lncRNA": ("lncRNA",),
    }.get(rna_class, ("Unresolved ncRNA",))


def _component_field(component: dict, key_prefix: str) -> str:
    role = str(component.get("role") or "component")
    required = "required" if component.get("required") else "optional"
    text = st.text_area(
        f"{component['name']} DNA ({required})",
        height=90,
        key=f"{key_prefix}_{role}",
        help=component.get("rationale", ""),
        placeholder="Paste RNA-specific processing/context DNA sequence...",
    )
    if not text.strip():
        return ""
    try:
        sequence, record = parse_single_nucleotide_input(text, name=component["name"])
        record = render_legacy_identity_summary(sequence, record, key_prefix=key_prefix+"_"+role+"_metadata", name=component["name"], editable_name=False)
        st.session_state[key_prefix+"_"+role+"_source_metadata"] = record
        return sequence
    except ValueError as exc:
        st.error(str(exc))
        return text


def _vector_architecture_rows(vector: SequenceDocument) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    keywords = (
        "promoter", "mcs", "multiple cloning", "terminator", "polyaden",
        "t7", "u6", "h1", "7sk", "rrn", "pol i", "pol iii",
    )
    for feature in vector.features or []:
        label = str(feature.get("label") or feature.get("type") or "feature")
        text = f"{feature.get('type', '')} {label}".casefold()
        if any(term in text for term in keywords):
            rows.append(
                {
                    "Feature": label,
                    "Type": feature.get("type", ""),
                    "Start": int(feature.get("start", 0)) + 1,
                    "End": int(feature.get("end", 0)),
                    "Strand": feature.get("strand", 0),
                }
            )
    return rows


def _render_rna_vector_input() -> SequenceDocument | None:
    st.markdown("### Expression vector")
    st.caption(
        "Use a validated RNA-expression vector whenever possible. CloneOne uses the promoter, "
        "MCS/insertion region and generic transcription-termination architecture already present "
        "in the vector rather than requiring those sequences again in the RNA cassette."
    )
    source = st.radio(
        "Vector source",
        ("Paste vector DNA", "Upload vector file"),
        horizontal=True,
        key="rna_clone_vector_source_v130",
    )
    vector: SequenceDocument | None = None
    if source == "Paste vector DNA":
        name = st.text_input(
            "Vector name", value="RNA_expression_vector", key="rna_clone_vector_name_v130"
        )
        text = st.text_area(
            "Paste circular vector DNA",
            height=150,
            key="rna_clone_vector_text_v130",
            placeholder="Paste plasmid/vector DNA sequence...",
        )
        if text.strip():
            try:
                parsed_vectors = parse_pasted_sequences(text, name=name or "RNA_expression_vector")
                if len(parsed_vectors) != 1:
                    raise ValueError("Select one vector record for this input.")
                vector = parsed_vectors[0]
                sequence = vector.sequence.replace("U", "T")
            except ValueError as exc:
                st.error(str(exc))
                vector = None
                sequence = ""
            if sequence and set(sequence) <= set("ACGTN"):
                vector.sequence = sequence
                vector.molecule_type = MoleculeType.DNA
                vector.topology = "circular"
            else:
                vector = None
                st.error("Vector input must contain DNA symbols A/C/G/T/N only.")
    else:
        uploaded = limited_file_uploader(
            "Upload RNA expression vector",
            role="plasmid",
            slot="rna_clone_vector_upload_v130",
            type=SEQUENCE_UPLOAD_EXTENSIONS,
            key="rna_clone_vector_upload_widget_v130",
            help="GenBank, SnapGene .dna, FASTA and other CloneOne-supported vector formats.",
        )
        if uploaded is not None:
            try:
                docs = _cached("rna_vector_parse_cache",fingerprint(uploaded.name,uploaded.getvalue()),lambda: parse_uploaded_sequences(uploaded,source_method="RNA Expression Cloning vector upload"))
                labels = {
                    f"{doc.name} — {doc.length:,} bp": doc
                    for doc in docs
                    if doc.molecule_type is MoleculeType.DNA
                }
                if labels:
                    selected = st.selectbox(
                        "Vector record", tuple(labels), key="rna_clone_vector_record_v130"
                    )
                    vector = labels[selected]
            except Exception as exc:  # noqa: BLE001
                st.error(str(exc))
    if isinstance(vector, SequenceDocument):
        vector = render_input_identity(vector,key_prefix="rna_vector_metadata",editable_name=source != "Paste vector DNA")
        render_input_summary(vector)
        architecture = _vector_architecture_rows(vector)
        if architecture:
            st.dataframe(pd.DataFrame(architecture), width="stretch", hide_index=True)
        else:
            st.info(
                "No promoter/MCS/terminator annotations were detected. The vector sequence can still "
                "be used for cloning, but its RNA-expression architecture should be verified manually."
            )
    return vector


def _restriction_message(message: str) -> str:
    if "requires a compatible assembly workflow" in message:
        head = message.split(" requires", 1)[0]
        return f"{head}: use Type IIS / assembly cloning or choose a conventional restriction enzyme."
    return message


def _render_construct_map(result, title: str) -> None:
    if not getattr(result, "sequence", ""):
        return
    features = deepcopy(getattr(result, "features", []) or [])
    for feature in features:
        if str(feature.get("label", "")).casefold() == "insert":
            feature["label"] = "RNA cassette"
            feature["type"] = feature.get("type") or "ncRNA"
    svg = plasmid_svg(
        len(result.sequence),
        result.left_junction,
        result.right_junction,
        features,
        title=title,
        size=560,
    )
    st_components.html(svg, height=600)


def _render_restriction_cloning(vector: SequenceDocument, cassette: SequenceDocument) -> None:
    vector_seq = vector.sequence.replace("U", "T")
    insert = cassette.sequence.replace("U", "T")
    steps = st.tabs(["1. Strategy & sites", "2. Prepared RNA cassette", "3. Digest", "4. Ligation & clone"])

    names = tuple(conventional_site_addition_names())
    if not names:
        st.error("No conventional restriction enzymes are available for automatic terminal-site cloning.")
        return

    mode_label = st.radio(
        "Restriction-cloning mode",
        ("Double digest — directional", "Single digest — non-directional"),
        horizontal=True,
        key="rna_clone_restriction_mode_v131",
    )
    digest_mode = "double" if mode_label.startswith("Double") else "single"
    if digest_mode == "double":
        c1, c2 = st.columns(2)
        left = c1.selectbox(
            "5′ restriction enzyme",
            names,
            index=names.index("NcoI") if "NcoI" in names else 0,
            key="rna_clone_left_enzyme_v131",
        )
        right = c2.selectbox(
            "3′ restriction enzyme",
            names,
            index=names.index("XhoI") if "XhoI" in names else min(1, len(names) - 1),
            key="rna_clone_right_enzyme_v131",
        )
    else:
        left = st.selectbox(
            "Restriction enzyme used at both RNA-cassette ends",
            names,
            index=names.index("NdeI") if "NdeI" in names else 0,
            key="rna_clone_single_enzyme_v131",
        )
        right = left

    selected = list(dict.fromkeys([left, right]))
    _sync_clone(cassette,vector,"Restriction cloning",left,right,digest_mode)
    check = _cached("rna_restriction_check_cache",fingerprint(vector_seq,insert,left,right,digest_mode),lambda: validate_restriction_plan(vector_seq,insert,left,right,digest_mode,True))
    st.session_state["rna_clone_restriction_plan_v131"] = {
        "mode": digest_mode, "left": left, "right": right, "valid": check.valid
    }

    with steps[0]:
        rows = []
        for enzyme in selected:
            meta = ENZYMES[enzyme]
            rows.append({
                "Enzyme": enzyme,
                "Recognition site": meta["site"],
                "Cut": meta["elucidate"],
                "End type": meta["end_type"],
                "Overhang": meta["overhang"] or ("blunt" if meta["end_type"] == "blunt" else "sequence-dependent"),
            })
        st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)
        verify_rows = [
            {
                "Molecule": "Vector",
                "Enzyme": enzyme,
                "Site": ENZYMES[enzyme]["site"],
                "Count": check.vector_counts.get(enzyme, 0),
                "Required": "exactly 1",
            }
            for enzyme in selected
        ] + [
            {
                "Molecule": "Original RNA cassette",
                "Enzyme": enzyme,
                "Site": ENZYMES[enzyme]["site"],
                "Count": check.insert_counts.get(enzyme, 0),
                "Required": "0 internal sites",
            }
            for enzyme in selected
        ]
        st.markdown("#### Verification")
        st.dataframe(pd.DataFrame(verify_rows), width="stretch", hide_index=True)
        for error in check.errors:
            st.error(_restriction_message(error))
        for warning in check.warnings:
            st.warning(_restriction_message(warning))
        if check.valid:
            st.success("Restriction sites are compatible with the vector and the original RNA cassette.")
        with st.expander("Detected commercial restriction sites in the vector and original RNA cassette", expanded=False):
            vcol, icol = st.columns(2)
            with vcol:
                st.markdown("**Vector**")
                st.dataframe(pd.DataFrame(_cached("rna_vector_scan_cache",fingerprint(vector_seq),lambda: commercial_site_scan(vector_seq,True))), width="stretch", hide_index=True, height=260)
            with icol:
                st.markdown("**Original RNA cassette**")
                st.dataframe(pd.DataFrame(_cached("rna_insert_scan_cache",fingerprint(insert),lambda: commercial_site_scan(insert,False))), width="stretch", hide_index=True, height=260)

    prepared = st.session_state.get("rna_clone_prepared_insert_v131")
    prepared_check = st.session_state.get("rna_clone_prepared_check_v131")

    with steps[1]:
        if not check.valid:
            st.info("Resolve the restriction-site verification issues first.")
        else:
            if len(insert)<18:
                st.info("Supply a longer precursor/context or a synthesized fragment; terminal PCR primer design needs at least 18 nt.")
                return
            f_ann, r_ann = _cached("rna_annealing_cache",fingerprint(insert),lambda: optimize_terminal_annealing_primers(insert,target_tm=60.0))
            other_f = [] if digest_mode == "single" else [ENZYMES[right]["site"]]
            other_r = [] if digest_mode == "single" else [ENZYMES[left]["site"]]
            left_ladder = suggest_ladder(ENZYMES[left]["site"], other_f, "", f_ann)
            right_ladder = suggest_ladder(ENZYMES[right]["site"], other_r, "", r_ann)
            primer_rows = [
                {
                    "Primer": "RNA-For",
                    "Recommended ladder": left_ladder,
                    "Restriction enzyme": left,
                    "Recognition site": ENZYMES[left]["site"],
                    "RNA-cassette annealing region": f_ann,
                },
                {
                    "Primer": "RNA-Rev",
                    "Recommended ladder": right_ladder,
                    "Restriction enzyme": right,
                    "Recognition site": ENZYMES[right]["site"],
                    "RNA-cassette annealing region": r_ann,
                },
            ]
            st.dataframe(pd.DataFrame(primer_rows), width="stretch", hide_index=True)
            if st.button("Add selected restriction site(s) to RNA cassette", type="primary", width="stretch", key="rna_clone_prepare_insert_v131"):
                prepared_value = prepare_insert_with_restriction_sites(
                    insert, left, right, digest_mode, left_ladder, reverse_complement(right_ladder)
                )
                st.session_state["rna_clone_prepared_insert_v131"] = prepared_value
                st.session_state["rna_clone_prepared_check_v131"] = verify_prepared_restriction_plan(
                    vector_seq, prepared_value, left, right, digest_mode, True
                )
                guidance = primer_annealing_guidance(f_ann, r_ann)
                st.session_state["rna_clone_primers_v131"] = [
                    {
                        "Primer": "RNA-For",
                        "Sequence 5′→3′": build_cloning_primer(f_ann, ENZYMES[left]["site"], left_ladder, ""),
                        "Restriction enzyme": left,
                    },
                    {
                        "Primer": "RNA-Rev",
                        "Sequence 5′→3′": build_cloning_primer(r_ann, ENZYMES[right]["site"], right_ladder, ""),
                        "Restriction enzyme": right,
                    },
                    {
                        "Primer": "Annealing guidance",
                        "Sequence 5′→3′": f"Forward {guidance['forward_tm']} °C / Reverse {guidance['reverse_tm']} °C",
                        "Restriction enzyme": "Guidance",
                    },
                ]
            prepared = st.session_state.get("rna_clone_prepared_insert_v131")
            prepared_check = st.session_state.get("rna_clone_prepared_check_v131")
            if prepared:
                st.success(f"Prepared RNA cassette: {len(prepared):,} bp")
                st.code(prepared, language=None, wrap_lines=True)
            if prepared_check:
                verify_rows = [
                    {
                        "Molecule": "Vector",
                        "Enzyme": enzyme,
                        "Count": prepared_check.vector_counts.get(enzyme, 0),
                        "Required": "exactly 1",
                    }
                    for enzyme in selected
                ] + [
                    {
                        "Molecule": "Prepared RNA cassette",
                        "Enzyme": enzyme,
                        "Count": prepared_check.prepared_counts.get(enzyme, 0),
                        "Required": "exactly 2 terminal sites",
                    }
                    for enzyme in selected
                ]
                st.markdown("#### Verification after adding restriction sites")
                st.dataframe(pd.DataFrame(verify_rows), width="stretch", hide_index=True)
                for error in prepared_check.errors:
                    st.error(_restriction_message(error))
                for warning in prepared_check.warnings:
                    st.warning(_restriction_message(warning))

    digest = st.session_state.get("rna_clone_digest_v131")
    with steps[2]:
        if not (prepared and prepared_check and prepared_check.valid):
            st.info("Prepare the RNA cassette and pass the second verification first.")
        else:
            if st.button("Digest vector and prepared RNA cassette", type="primary", width="stretch", key="rna_clone_digest_v131_button"):
                st.session_state["rna_clone_digest_v131"] = digest_restriction_plan(
                    vector_seq, prepared, left, right, digest_mode, True, vector.features
                )
            digest = st.session_state.get("rna_clone_digest_v131")
            if digest:
                if not digest.success:
                    st.error(digest.message)
                else:
                    st.success(digest.message)
                    rows = []
                    for fragment in digest.vector_fragments:
                        rows.append({
                            "Fragment": fragment["id"],
                            "Length (bp)": fragment["length"],
                            "Start end": fragment["start_enzyme"],
                            "End end": fragment["end_enzyme"],
                            "Recommendation": "Recommended" if fragment["recommended"] else "Alternative",
                        })
                    st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)
                    ids = [fragment["id"] for fragment in digest.vector_fragments]
                    current = st.session_state.get("rna_clone_selected_vector_fragment_v131")
                    if current not in ids:
                        st.session_state["rna_clone_selected_vector_fragment_v131"] = digest.recommended_fragment_id if digest.recommended_fragment_id in ids else ids[0]
                    selected_fragment = st.selectbox(
                        "Vector fragment used for ligation",
                        ids,
                        index=ids.index(st.session_state["rna_clone_selected_vector_fragment_v131"]),
                        key="rna_clone_fragment_select_v131",
                    )
                    invalidate_changed(st.session_state,"rna_clone_fragment_signature",fingerprint(selected_fragment),exact=("rna_clone_result_v131",))
                    st.session_state["rna_clone_selected_vector_fragment_v131"] = selected_fragment
                    ok, messages = selected_fragment_ligation_check(digest, selected_fragment)
                    for msg in messages:
                        st.error(_restriction_message(msg))
                    st_components.html(restriction_digest_svg(digest, selected_fragment, "digest"), height=260)
                    st.caption("Blue = selected vector fragment; green = digested RNA cassette.")
                    with st.expander("View digested sequences", expanded=False):
                        chosen = next(fragment for fragment in digest.vector_fragments if fragment["id"] == selected_fragment)
                        st.markdown(f"**Vector fragment {selected_fragment}**")
                        st.code(chosen["sequence"], language=None)
                        st.markdown("**Digested RNA cassette**")
                        st.code(digest.digested_insert, language=None)

    with steps[3]:
        digest = st.session_state.get("rna_clone_digest_v131")
        selected_fragment = st.session_state.get("rna_clone_selected_vector_fragment_v131")
        if not digest or not getattr(digest, "success", False) or not selected_fragment:
            st.info("Digest the vector and prepared RNA cassette first.")
        else:
            ok, messages = selected_fragment_ligation_check(digest, selected_fragment)
            if not ok:
                for msg in messages:
                    st.error(_restriction_message(msg))
            else:
                st_components.html(restriction_digest_svg(digest, selected_fragment, "ligation"), height=260)
                if st.button("Ligate and create final RNA construct", type="primary", width="stretch", key="rna_clone_ligate_v131"):
                    result = ligate_selected_restriction_fragment(digest, selected_fragment)
                    if getattr(result, "features", None):
                        for feature in result.features:
                            if str(feature.get("label", "")).casefold() == "insert":
                                feature["label"] = cassette.name
                                feature["type"] = "ncRNA"
                    _save_construct(result,cassette)
                result = st.session_state.get("rna_clone_result_v131")
                if result and getattr(result, "success", False):
                    st.success(f"Final restriction-cloned RNA construct: {len(result.sequence):,} bp")
                    st_components.html(restriction_rough_circle_svg(digest, selected_fragment), height=245)
                    st.caption("Blue = vector backbone; green = RNA cassette.")


def _render_hidden_cloning_strategy(cassette: SequenceDocument) -> None:
    st.markdown("### 4. Cloning strategy")
    vector = _render_rna_vector_input()
    if not isinstance(vector, SequenceDocument) or not vector.sequence:
        for key in RNA_CLONE_RESULTS: st.session_state.pop(key,None)
        return
    st.session_state["rna_clone_vector_v131"] = vector

    method = st.selectbox(
        "Cloning method",
        ("Restriction cloning", "Gibson Assembly", "Golden Gate", "Homology / recombination"),
        key="rna_clone_method_v131",
    )
    vector_seq = vector.sequence.replace("U", "T")
    insert = cassette.sequence.replace("U", "T")

    if method == "Restriction cloning":
        _render_restriction_cloning(vector, cassette)
        return

    if method == "Gibson Assembly":
        pos = st.number_input(
            "Vector insertion position (0-based)",
            min_value=0,
            max_value=max(0, len(vector_seq)),
            value=min(len(vector_seq), max(0, len(vector_seq) // 2)),
            step=1,
            key="rna_clone_gibson_pos_v131",
        )
        overlap = st.slider("Overlap length", 15, 60, 25, key="rna_clone_gibson_overlap_v131")
        _sync_clone(cassette,vector,method,int(pos),int(overlap))
        if st.button("Create Gibson assembly model", type="primary", width="stretch", key="rna_clone_run_gibson_v131"):
            result, fp, rp = gibson_design(vector_seq, insert, int(pos), int(overlap), vector.features)
            st.session_state["rna_clone_primers_v131"] = [
                {"Primer": "RNA cassette forward", "Sequence 5′→3′": fp},
                {"Primer": "RNA cassette reverse", "Sequence 5′→3′": rp},
            ]
            _save_construct(result,cassette)

    elif method == "Golden Gate":
        pos = st.number_input(
            "Vector insertion position (0-based)",
            min_value=0,
            max_value=max(0, len(vector_seq)),
            value=min(len(vector_seq), max(0, len(vector_seq) // 2)),
            step=1,
            key="rna_clone_gg_pos_v131",
        )
        enzyme = st.selectbox("Type IIS enzyme", tuple(TYPE_IIS), key="rna_clone_gg_enzyme_v131")
        c1, c2 = st.columns(2)
        left_oh = c1.text_input("5′ overhang", value="AATG", max_chars=4, key="rna_clone_gg_left_v131").upper()
        right_oh = c2.text_input("3′ overhang", value="GCTT", max_chars=4, key="rna_clone_gg_right_v131").upper()
        _sync_clone(cassette,vector,method,int(pos),enzyme,left_oh,right_oh)
        st.caption("PCR preparation adds the displayed overhang bases outside the unchanged RNA cassette; internal sites must be absent.")
        if st.button("Create Golden Gate construct model", type="primary", width="stretch", disabled=(len(left_oh) != 4 or len(right_oh) != 4), key="rna_clone_run_gg_v131"):
            result = golden_gate_design(vector_seq, insert, int(pos), left_oh, right_oh, vector.features,enzyme=enzyme)
            result.metadata = dict(result.metadata or {}, enzyme=enzyme)
            st.session_state["rna_clone_primers_v131"] = []
            _save_construct(result,cassette)

    else:
        pos = st.number_input(
            "Vector insertion position (0-based)",
            min_value=0,
            max_value=max(0, len(vector_seq)),
            value=min(len(vector_seq), max(0, len(vector_seq) // 2)),
            step=1,
            key="rna_clone_homology_pos_v131",
        )
        arm = st.slider("Homology-arm length", 20, 80, 40, key="rna_clone_homology_arm_v131")
        _sync_clone(cassette,vector,method,int(pos),int(arm))
        st.caption("This is plasmid overlap assembly. A genomic recombination design requires an explicit target locus and replacement interval.")
        if st.button("Create homology/recombination model", type="primary", width="stretch", key="rna_clone_run_homology_v131"):
            result, fp, rp = homology_design(vector_seq, insert, int(pos), int(arm), vector.features)
            st.session_state["rna_clone_primers_v131"] = [
                {"Primer": "RNA cassette forward", "Sequence 5′→3′": fp},
                {"Primer": "RNA cassette reverse", "Sequence 5′→3′": rp},
            ]
            _save_construct(result,cassette)


def _render_rna_construct_validation(cassette: SequenceDocument) -> None:
    result = st.session_state.get("rna_clone_result_v131")
    if result is None:
        st.info("Create a cloning strategy result first.")
        return
    if not getattr(result, "success", False):
        st.error(getattr(result, "message", "Cloning model failed."))
        return

    checks=validate_rna_construct(result,cassette,st.session_state.get("rna_expression_plan_v130"))
    st.dataframe(pd.DataFrame(checks), width="stretch", hide_index=True)
    primers = st.session_state.get("rna_clone_primers_v131", [])
    if primers:
        st.markdown("#### Cloning primers / overlaps")
        st.dataframe(pd.DataFrame(primers), width="stretch", hide_index=True)
    if getattr(result, "notes", None):
        for note in result.notes:
            st.caption(str(note))


def _render_final_rna_construct(cassette: SequenceDocument) -> None:
    result = st.session_state.get("rna_clone_result_v131")
    vector = st.session_state.get("rna_clone_vector_v131")
    if result is None:
        st.info("Create a cloning strategy result first.")
        return
    if not getattr(result, "success", False):
        st.error(getattr(result, "message", "Cloning model failed."))
        return

    title = f"{getattr(vector, 'name', 'vector')}_{cassette.name}_RNA_construct"
    st.success(getattr(result, "message", "RNA expression construct generated."))
    _render_construct_map(result, title)
    features = deepcopy(getattr(result, "features", []) or [])
    if features:
        st.dataframe(pd.DataFrame(features), width="stretch", hide_index=True)
    st.code(result.sequence, language=None, wrap_lines=True)
    branded_download_button(
        st,
        "Download final RNA expression construct as FASTA",
        f">{title}\n{result.sequence}\n",
        f"{title}.fasta",
        "text/plain",
        tool="RNA Expression Cloning",
        width="stretch",
        key="rna_clone_final_fasta_v131",
    )

    branded_download_button(st,"Download annotated RNA construct as GenBank",
        annotated_genbank(title,result.sequence,result.features,provenance=result.metadata),f"{title}.gb","text/plain",
        tool="RNA Expression Cloning",key="rna_final_genbank")
    branded_download_button(st,"Download construct checks and provenance",json.dumps(result.metadata,indent=2,default=str),
        f"{title}_checks.json","application/json",tool="RNA Expression Cloning",key="rna_final_checks")


def render_rna_expression_cloning_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("RNA Expression Cloning")
    reset.button(
        "Reset RNA workflow",
        width="stretch",
        key="rna_expression_reset_v130",
        on_click=_reset_rna_expression,
    )
    st.write(
        "Prepare a functional RNA expression insert, preserve the intended RNA sequence and orientation, "
        "then clone the finalized RNA cassette into an expression vector. The complete workflow stays in "
        "this RNA window while shared cloning engines are reused internally."
    )

    document = render_shared_sequence_input(
        key_prefix="rna_expression_input_v130",
        accepted_molecule=("DNA", "RNA"),
        default_category="insert",
        section_title="1. RNA / RNA-encoding sequence input",
    )
    invalidate_changed(st.session_state,'rna_input_signature',fingerprint(document),
        exact=('rna_expression_plan_v130','rna_expression_cassette_v130',*RNA_CLONE_RESULTS))
    if (
        not document
        or not document.is_valid
        or document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}
    ):
        return

    st.markdown("### 2. Sequence orientation and RNA expression context")
    imported=evidence_input(document.sequence,document.molecule_type.value,"rna_evidence","Infernal")
    available_features=list(document.features)+evidence_rna_features(imported or {})
    candidates=[i for i,f in enumerate(available_features) if str(f.get('type','')).casefold() in RNA_FEATURE_TYPES]
    mode=st.selectbox('RNA sequence scope',('Whole record is my RNA insert','Extract an annotated RNA feature'),
                      index=1 if candidates else 0,key='rna_expression_scope')
    feature_index=None
    if mode.startswith('Extract'):
        if not candidates:
            st.info('Import a coordinate-assigned RNA annotation or choose the whole record explicitly.')
            for key in ('rna_expression_plan_v130','rna_expression_cassette_v130',*RNA_CLONE_RESULTS): st.session_state.pop(key,None)
            return
        feature_index=st.selectbox('RNA feature',candidates,
            format_func=lambda i:f"{available_features[i].get('label') or available_features[i].get('type')} · {int(available_features[i]['start'])+1}–{available_features[i]['end']}",key='rna_expression_feature')
    orientation = st.selectbox('How is the supplied sequence oriented?',RNA_INPUT_ORIENTATIONS,
        index=3 if feature_index is not None else 0,key='rna_expression_orientation_v130')
    flank5=flank3=0
    if feature_index is not None:
        c1,c2=st.columns(2)
        flank5=c1.number_input('5′ precursor flank (nt)',0,10000,0,key='rna_expression_flank5')
        flank3=c2.number_input('3′ precursor flank (nt)',0,10000,0,key='rna_expression_flank3')
    try:
        with guarded_operation('rna_analysis',document.length):
            resolved=resolve_rna_expression_sequence(document.sequence,molecule_type=document.molecule_type,
                orientation=orientation,features=available_features,feature_index=feature_index,
                selection_mode='feature' if feature_index is not None else 'whole_record',flank_5=int(flank5),flank_3=int(flank3))
    except ValueError as exc:
        for key in ('rna_expression_plan_v130','rna_expression_cassette_v130',*RNA_CLONE_RESULTS): st.session_state.pop(key,None)
        st.error(str(exc));return
    st.caption(resolved['basis'])
    if resolved['partial']: st.warning('Partial or fuzzy RNA boundaries are retained; mature-product identity needs review.')


    domain = st.segmented_control(
        "Biological expression domain",
        RNA_DOMAINS,
        default=PROKARYOTIC_DOMAIN,
        key="rna_expression_domain_v130",
        width="stretch",
    ) or PROKARYOTIC_DOMAIN
    classified_document=deepcopy(document)
    classified_document.sequence=resolved['dna_insert']
    if feature_index is not None: classified_document.features=[available_features[feature_index]]
    classification=classify_rna_sequence(classified_document,domain=domain)
    detected=classification.results['classification']
    st.caption(f"RNA evidence: {detected['rna_class']} · {detected['subtype']} · {detected['basis']}")
    class_options=_expression_class_options(domain)
    suggested_class=detected['rna_class'] if detected['rna_class'] in class_options else 'Other ncRNA / uncertain'
    class_signature=fingerprint(document.sequence,feature_index,orientation,domain,imported)
    if st.session_state.get('rna_classification_signature')!=class_signature:
        st.session_state['rna_classification_signature']=class_signature
        st.session_state['rna_expression_class_v130']=suggested_class
        subtype_choices=_subtype_options(domain,suggested_class)
        st.session_state['rna_expression_subtype_v130']=detected['subtype'] if detected['subtype'] in subtype_choices else subtype_choices[0]
    rna_class=st.selectbox('RNA class',class_options,key='rna_expression_class_v130')
    subtype_choices=_subtype_options(domain,rna_class)
    if st.session_state.get('rna_expression_subtype_v130') not in subtype_choices: st.session_state['rna_expression_subtype_v130']=subtype_choices[0]
    subtype=st.selectbox('RNA subtype',subtype_choices,key='rna_expression_subtype_v130')
    if rna_class!=suggested_class or subtype!=detected['subtype']: st.caption('Manual RNA classification override recorded; model/annotation evidence remains separate.')
    source_taxon=st.selectbox('RNA source taxon',('Unknown','Bacteria','Archaea','Mammal','Yeast','Insect','Plant','Other'),key='rna_expression_source_taxon')
    compartment=st.selectbox('Intended RNA compartment',('Native / unspecified','Cytosolic / nuclear','Mitochondrial','Other / unsupported'),key='rna_expression_compartment')
    hosts = host_options(domain)
    host = st.selectbox("Expression host / cell system", hosts, key="rna_expression_host_v130")
    host_descriptions = (
        PROKARYOTIC_RNA_HOSTS if domain == PROKARYOTIC_DOMAIN else EUKARYOTIC_RNA_HOSTS
    )
    st.caption(host_descriptions[host])
    objective = st.selectbox(
        "Experimental objective", RNA_OBJECTIVES, key="rna_expression_objective_v130"
    )
    optimization_mode = st.selectbox(
        "RNA expression optimization policy",
        RNA_OPTIMIZATION_MODES,
        key="rna_expression_optimization_v130",
    )

    plan_identity=fingerprint(document,resolved,domain,rna_class,subtype,host,objective,optimization_mode,source_taxon,compartment,imported)
    invalidate_changed(st.session_state,'rna_plan_signature',plan_identity,
        exact=('rna_expression_plan_v130','rna_expression_cassette_v130',*RNA_CLONE_RESULTS))
    if st.button(
        "Prepare RNA expression architecture",
        type="primary",
        width="stretch",
        key="rna_expression_plan_run_v130",
    ):
        try:
            plan = plan_rna_expression(
                RNAExpressionRequest(
                    domain=domain,
                    rna_class=rna_class,
                    subtype=subtype,
                    host=host,
                    objective=objective,
                    optimization_mode=optimization_mode,
                    source_taxon=source_taxon,compartment=compartment,
                )
            )
            plan.input_ids = [document.record_id]
            plan.settings.update(parent_fingerprint=plan_identity,classification=detected,manual_override=rna_class!=suggested_class or subtype!=detected["subtype"])
            st.session_state["rna_expression_plan_v130"] = plan
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))
    plan = st.session_state.get("rna_expression_plan_v130")
    if not isinstance(plan, ResultEnvelope):
        return

    st.markdown("### 3. RNA expression cassette preparation")
    st.caption("Resolve the RNA insert and only the RNA-specific context that must travel with the construct.")
    st.write(plan.results["system"]+" · "+plan.results["compatibility"])
    for warning in plan.warnings: st.info(warning)
    if plan.results.get("vector_requirements"): st.dataframe(plan.results["vector_requirements"],hide_index=True,width="stretch")

    components = list(plan.results.get("components", []))
    component_sequences: dict[str, str] = {}
    context_components = [item for item in components if item.get("role") != "rna_gene"]
    if context_components:
        st.markdown("#### RNA-specific processing/context sequences")
        for component in context_components:
            component_sequences[component["role"]] = _component_field(
                component, "rna_expression_component_v130"
            )

    st.markdown("#### RNA insert to clone")
    st.code(resolved["dna_insert"], language=None, wrap_lines=True)
    st.caption(
        "No codon optimization is applied. For minus-strand genomic input, CloneOne reverse-complements the supplied DNA to preserve the intended RNA transcript orientation."
    )

    opt1, opt2 = st.columns(2)
    terminator_mode = opt1.selectbox(
        "Transcription terminator / 3′ boundary",
        (
            "Use vector termination architecture (recommended)",
            "Add native terminator / 3′ context to the RNA cassette",
            "Add custom transcription terminator to the RNA cassette",
        ),
        key="rna_expression_terminator_mode_v131",
    )
    stop_option=opt2.selectbox('Terminal stop codon',('Not applicable (noncoding RNA)',),
        key='rna_expression_stop_option_v131',help='A stop codon is not a transcription terminator. Translate a defined CDS in the CDS workflow.')
    if terminator_mode != "Use vector termination architecture (recommended)":
        component_sequences["terminator"] = st.text_area(
            "Terminator / 3′ boundary DNA",
            height=90,
            key="rna_expression_terminator_text_v131",
            placeholder="Paste the terminator or required 3′ boundary/context DNA...",
        )
        if component_sequences["terminator"].strip():
            try:
                terminator_sequence, terminator_record = parse_single_nucleotide_input(component_sequences["terminator"], name="RNA terminator")
                render_legacy_identity_summary(terminator_sequence,terminator_record,key_prefix="rna_terminator_metadata",editable_name=False)
                component_sequences["terminator"] = terminator_sequence
            except ValueError as exc:
                st.error(str(exc))

    cassette_name = st.text_input(
        "RNA cassette name",
        value=f"{document.name}_RNA_cassette",
        key="rna_expression_cassette_name_v130",
    )
    cassette_identity=fingerprint(plan_identity,component_sequences,terminator_mode,stop_option,cassette_name)
    invalidate_changed(st.session_state,'rna_cassette_signature',cassette_identity,
        exact=('rna_expression_cassette_v130',*RNA_CLONE_RESULTS))
    if st.button(
        "Finalize RNA cassette",
        type="primary",
        width="stretch",
        key="rna_expression_cassette_build_v130",
    ):
        try:
            if terminator_mode != "Use vector termination architecture (recommended)" and not component_sequences.get("terminator", "").strip():
                raise ValueError("Supply the selected terminator/3′ context DNA before finalizing.")
            rna_gene_sequence = resolved["dna_insert"]
            cassette = assemble_rna_expression_cassette(
                name=cassette_name,
                rna_sequence=rna_gene_sequence,
                component_sequences=component_sequences,
                required_components=components,
            )
            cassette.annotations.update(
                {
                    "rna_input_orientation": orientation,
                    "parent_fingerprint":cassette_identity,"expression_settings":dict(plan.settings),
                    "polymerase":plan.results["polymerase"],"resolved_input":resolved,
                    "mature_rna":resolved["mature_rna"],
                    "primary_transcript_status":"UNVERIFIED until initiation/termination boundaries are defined",
                    "source_strand": resolved["source_strand"],
                    "intended_rna_transcript": resolved["rna_transcript"],
                    "vector_promoter_terminator_not_bundled": terminator_mode == "Use vector termination architecture (recommended)",
                    "terminator_source": terminator_mode,
                    "translation_stop_codon": stop_option,
                }
            )
            st.session_state["rna_expression_cassette_v130"] = cassette
            st.session_state.pop("rna_clone_result_v131", None)
            st.session_state.pop("rna_clone_digest_v131", None)
            st.session_state.pop("rna_clone_prepared_insert_v131", None)
            st.session_state.pop("rna_clone_prepared_check_v131", None)
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))

    cassette = st.session_state.get("rna_expression_cassette_v130")
    if not isinstance(cassette, SequenceDocument):
        return

    st.success("RNA cassette finalized. Continue with the Cloning Strategy tab below.")
    st.code(cassette.sequence, language=None, wrap_lines=True)
    st.dataframe(pd.DataFrame(cassette.features), width="stretch", hide_index=True)
    from visualization import linear_map_svg
    st_components.html(linear_map_svg(len(cassette.sequence),features=deepcopy(cassette.features)),height=280)
    folding_controls(cassette.sequence,"rna_fold","Prepared cassette DNA converted to RNA; promoter/terminator may lie outside the actual transcript")
    cols = st.columns(2)
    branded_download_button(
        cols[0],
        "Download RNA expression plan as CSV",
        rna_expression_plan_csv(plan),
        f"{document.name}_rna_expression_plan.csv",
        "text/csv",
        tool="RNA Expression Cloning",
        width="stretch",
        key="rna_expression_plan_csv_v130",
    )
    branded_download_button(
        cols[1],
        "Download finalized RNA cassette as FASTA",
        cassette_fasta(cassette),
        f"{cassette.name}.fasta",
        "text/plain",
        tool="RNA Expression Cloning",
        width="stretch",
        key="rna_expression_cassette_fasta_v130",
    )

    cloning_tab, validation_tab, final_tab = st.tabs(
        ["4. Proceed to Cloning Strategy", "5. RNA construct validation", "6. Final construct"]
    )
    with cloning_tab:
        _render_hidden_cloning_strategy(cassette)
    with validation_tab:
        _render_rna_construct_validation(cassette)
    with final_tab:
        _render_final_rna_construct(cassette)

    st.markdown("### 7. Scientific scope")
    with st.expander("RNA-expression limitations and evidence", expanded=False):
        st.markdown(
            "RNA expression is optimized through orientation, vector compatibility, transcription architecture, processing context and RNA stability rather than CDS codon optimization. "
            "Promoters and generic transcription terminators are normally taken from the selected expression vector. RNA-family-specific processing or native terminator context may still need to remain with the RNA insert."
        )
        for reference in plan.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
