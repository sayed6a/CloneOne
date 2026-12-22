"""One recipient selector shared by GOI and protein analysis."""
from cloneone.services.analysis_identity import fingerprint
from cloneone.services.expression_hosts import (
    HOST_CATALOG,
    host_choices,
    lookup_host_taxonomy,
    resolve_host,
)
from cloneone.ui.i18n import st


def recipient_selector(key_prefix, *, host_key=None, default_system="prokaryotic", rna_context=False):
    host_key = host_key or key_prefix + "_host"
    system_key = key_prefix + "_system"
    previous = HOST_CATALOG.get(st.session_state.get(host_key), {})
    if system_key not in st.session_state:
        st.session_state[system_key] = previous.get("system", default_system)
    system = st.radio("Recipient / expression host category", ("prokaryotic", "eukaryotic"),
        format_func=lambda x: "Prokaryotic" if x == "prokaryotic" else "Eukaryotic",
        horizontal=True, key=system_key)
    choices = host_choices(system) + ["Custom expression host"]
    if st.session_state.get(host_key) not in choices:
        st.session_state[host_key] = choices[0]
    selected = st.selectbox("Expression host / cell system" if rna_context else "Expression host", choices, key=host_key,
        format_func=lambda x: "Komagataella phaffii (Pichia pastoris)" if x == "Komagataella phaffii" else x,
        help="E. coli B refers to a bacterial strain lineage. A mammalian B cell belongs in Eukaryotic.")
    if selected != "Custom expression host":
        result = resolve_host(selected, system)
    else:
        name = st.text_input("Custom strain / cell line / organism", key=key_prefix + "_custom_name", max_chars=160)
        scientific = st.text_input("Scientific organism name for taxonomy lookup", key=key_prefix + "_custom_species", max_chars=160,
            help="For an unlisted cell line, enter its source species here and the cell-line name above.")
        signature = fingerprint(name, scientific, system)
        saved = st.session_state.get(key_prefix + "_validated_custom", {})
        result = saved.get("result", {}) if saved.get("signature") == signature else {}
        st.caption("Validation first checks known aliases locally. If needed, it sends only the scientific organism name to NCBI Taxonomy.")
        if st.button("Validate custom host", key=key_prefix + "_validate_custom"):
            try:
                if not name.strip():
                    raise ValueError("Enter the custom strain or cell-line name.")
                result = resolve_host(name, system)
                if result["status"] != "resolved":
                    taxonomy = lookup_host_taxonomy(scientific or name)
                    result = resolve_host(name, system, taxonomy=taxonomy)
                st.session_state[key_prefix + "_validated_custom"] = {"signature":signature, "result":result}
            except (ValueError, KeyError, TypeError, RuntimeError) as exc:
                result = {}
                st.error(str(exc))
            except Exception:
                result = {}
                st.error("Taxonomy validation is unavailable. Enter a known host alias or retry the name lookup later.")
        if not result:
            st.info("Validate this custom host before planning. Its recipient identity has not been assigned." if rna_context else "Validate this custom host before optimization. Its category and profile have not been assigned.")
            return {"status":"unresolved", "name":name or selected, "requested_name":name,
                    "system":system, "group":"Custom / unknown", "profile":"", "genetic_code":11 if system=="prokaryotic" else 1}
    if rna_context:
        st.caption(f"{result['name']} · {result['group']} · {result['identity_method']}. RNA transcription and processing compatibility are checked separately.")
    else:
        st.caption(result["explanation"])
        if result.get("note"): st.caption(result["note"])
    return result
