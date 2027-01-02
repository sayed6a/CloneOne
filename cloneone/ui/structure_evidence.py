"""The structure-evidence panel: someone else's prediction, and a local search.

Two things are on this screen and neither of them is computed by CloneOne.

The first is an AlphaFold model's per-residue confidence, which says where a
protein is ordered and where it probably is not. For someone about to clone a
construct, that bears on where to truncate, where a tag can sit without landing
inside a folded region, and which stretch is likely to be eaten by host
proteases.

The second is a Foldseek search for structural relatives. A hit in the Protein
Data Bank is a protein somebody expressed, purified and solved, with published
construct boundaries. That is the only thing in CloneOne's whole protein section
that is evidence rather than inference -- and it is evidence about a relative,
which is why every line of text here says so.

The offline path comes first on the screen as well as in the code. A model file
the person downloaded works with no request made, and that is the path a
reproducible record should prefer, because a file can be archived beside the
result and a lookup cannot.
"""

from __future__ import annotations

import pandas as pd

from cloneone.services import alphafold_db
from cloneone.services.foldseek_runtime import (
    DATABASE_MISSING,
    PROSTT5_MISSING,
    runtime_report,
)
from cloneone.services.method_sources import references
from cloneone.services.structure_confidence import (
    CITATIONS as CONFIDENCE_CITATIONS,
)
from cloneone.services.structure_confidence import (
    LIMITATIONS as CONFIDENCE_LIMITATIONS,
)
from cloneone.services.structure_confidence import (
    profile_confidence,
)
from cloneone.services.structure_homology import (
    CITATIONS as HOMOLOGY_CITATIONS,
)
from cloneone.services.structure_homology import (
    LIMITATIONS as HOMOLOGY_LIMITATIONS,
)
from cloneone.services.structure_homology import (
    SEQUENCE_FIELDS,
    STRUCTURE_FIELDS,
    TARGET_DATABASES,
    easy_search_command,
)
from cloneone.ui.i18n import st
from cloneone.ui.upload_controls import limited_file_uploader

PROFILE_KEY = "structure_confidence_profile_v2220"
PROFILE_SOURCE_KEY = "structure_confidence_source_v2220"
LOOKUP_KEY = "structure_alphafold_lookup_v2220"

#: Said before the only button on this screen that opens a connection.
LOOKUP_DISCLOSURE = (
    "This sends **the accession you typed and nothing else** to AlphaFold DB at "
    "EMBL-EBI, and reads back the model. No sequence, file name, library content or "
    "identifier of yours goes with it, and the request follows no redirects. "
    "EMBL-EBI processes it under its own terms."
)

WHAT_THIS_IS = (
    "CloneOne does not predict protein structure. AlphaFold 2 needs a GPU and a "
    "terabyte-scale sequence database, so this section reads a model **AlphaFold has "
    "already published** -- served by EMBL-EBI under CC BY 4.0 -- and runs **Foldseek** "
    "on your own machine against a database you downloaded. Both are open source. "
    "Neither is CloneOne's work and neither is reported as such."
)


def _confidence_section(document) -> None:
    """Where a model says the protein is ordered, from a file or from a lookup."""

    st.markdown("#### Model confidence (AlphaFold)")
    st.caption(
        "Per-residue confidence, pLDDT, read from the B-factor column of an AlphaFold "
        "model. Regions below 50 overlap intrinsic disorder. **This is not a solubility "
        "prediction and not an expression yield.**"
    )

    source = st.radio(
        "Where the model comes from",
        ("A model file I have", "Look it up by UniProt accession"),
        key="structure_model_source_v2220",
        help=(
            "A file needs no network at all. Download one from alphafold.ebi.ac.uk in a "
            "browser, or use a model you already hold, and nothing leaves this machine."
        ),
    )

    if source == "A model file I have":
        upload = limited_file_uploader(
            "AlphaFold model file (PDB format)",
            role="insert",
            slot="structure_model",
            key="structure_model_upload_v2220",
            type=["pdb", "txt"],
        )
        if upload is not None:
            try:
                residues = alphafold_db.confidence_from_pdb(upload.getvalue())
            except ValueError as problem:
                st.warning(str(problem))
            else:
                st.session_state[PROFILE_KEY] = residues
                st.session_state[PROFILE_SOURCE_KEY] = f"file: {upload.name}"
    else:
        accession = st.text_input(
            "UniProt accession",
            key="structure_accession_v2220",
            placeholder="P0A7B8",
            help=(
                "The accession of the protein itself. AlphaFold DB has no entry for a "
                "construct: an insert with a tag and a linker on it is not a UniProt "
                "sequence, so look up the parent protein and read the result as being "
                "about that sequence."
            ),
        )
        st.caption(LOOKUP_DISCLOSURE)
        if st.button("Look up the model", key="structure_lookup_v2220", disabled=not accession):
            with st.spinner("Asking AlphaFold DB which model belongs to that accession"):
                found = alphafold_db.lookup(accession)
            st.session_state[LOOKUP_KEY] = found
            if found.completed and found.record and found.record.pdb_url:
                with st.spinner("Downloading the model"):
                    downloaded = alphafold_db.fetch_model(found.record.pdb_url)
                if downloaded["status"] == "completed":
                    try:
                        residues = alphafold_db.confidence_from_pdb(downloaded["text"])
                    except ValueError as problem:
                        st.warning(str(problem))
                    else:
                        st.session_state[PROFILE_KEY] = residues
                        st.session_state[PROFILE_SOURCE_KEY] = (
                            f"AlphaFold DB: {found.record.entry_id or found.accession}"
                        )
                else:
                    st.warning(downloaded["reason"])

        found = st.session_state.get(LOOKUP_KEY)
        if found is not None:
            if found.completed and found.record:
                st.dataframe(
                    pd.DataFrame(found.record.as_rows()), width="stretch", hide_index=True
                )
                if found.record.sequence and document is not None:
                    _compare_to_the_construct(found.record.sequence, document.sequence)
            else:
                st.info(found.reason)
            if found.sent:
                st.caption("Sent to EMBL-EBI: " + "; ".join(found.sent) + ".")

    residues = st.session_state.get(PROFILE_KEY)
    if not residues:
        return

    profile = profile_confidence(residues)
    st.caption(f"Model read from {st.session_state.get(PROFILE_SOURCE_KEY, 'a model file')}.")
    st.write(
        f"**{profile.length} residues** · mean pLDDT {profile.mean_confidence:.1f} "
        f"({profile.band_counts.get('very low', 0)} residues below 50)"
    )
    st.line_chart(
        pd.DataFrame(
            {"pLDDT": [item.confidence for item in residues]},
            index=pd.Index([item.position for item in residues], name="Residue"),
        )
    )
    st.dataframe(pd.DataFrame(profile.band_rows()), width="stretch", hide_index=True)
    if profile.ordered_segments:
        st.markdown("**Confident runs in the model**")
        st.dataframe(
            pd.DataFrame([segment.as_row() for segment in profile.ordered_segments]),
            width="stretch",
            hide_index=True,
        )
    for note in profile.notes():
        st.markdown(f"- {note}")
    st.caption(
        "Segments come from CloneOne's own display thresholds, not from a paper: a run at "
        f"or above pLDDT {profile.settings['order_threshold']:g}, bridged across fewer than "
        f"{profile.settings['bridge_gap']} low residues, at least "
        f"{profile.settings['minimum_segment']} residues long. AlphaFold's bands at 90, 70 "
        "and 50 are its own."
    )
    st.caption(
        "How much that choice matters, measured rather than asserted: on a model with a "
        "low-confidence shoulder either side of a confident core, moving the threshold "
        "between 50 and 70 — the boundary AlphaFold itself draws between \"low\" and "
        "\"confident\" — moved the reported start by 10 residues and the reported end by 9. "
        "Treat a boundary read off this screen as accurate to about that much, not to the "
        "residue."
    )


def _compare_to_the_construct(model_sequence: str, construct_sequence: str) -> None:
    """Say plainly how much of the construct on this screen the model covers.

    A model of the parent protein and a construct with a tag on it are not the
    same molecule, and a confidence profile read as though they were is the
    mistake this panel exists to avoid.
    """

    construct = "".join(str(construct_sequence or "").split()).upper().rstrip("*")
    model = "".join(str(model_sequence or "").split()).upper()
    if not construct or not model:
        return
    if construct == model:
        st.success("The model's sequence is exactly the sequence on this screen.")
        return
    if model in construct:
        extra = len(construct) - len(model)
        st.warning(
            f"The model covers the modelled protein only. Your sequence carries {extra} more "
            "residues than the model -- a tag, a linker or a cloning scar -- and the model "
            "says nothing about them."
        )
        return
    if construct in model:
        st.warning(
            "Your sequence is a fragment of the modelled protein. Confidence read off the "
            "whole model includes residues your construct does not contain."
        )
        return
    st.warning(
        "The model's sequence and the sequence on this screen are not the same protein and "
        "neither contains the other. Read the confidence profile as being about the model, "
        "not about your construct."
    )


def _homology_section(document) -> None:
    """Foldseek: what known structures look like this one, run on this machine."""

    st.markdown("#### Structural homologs (Foldseek)")
    st.caption(
        "Foldseek searches structure databases on your own machine. **Nothing is sent "
        "anywhere**: the program and the database are yours, and a hit in the Protein Data "
        "Bank is a protein somebody expressed, purified and solved."
    )

    report = runtime_report()
    if not report["available"]:
        st.info(report["reason"])
    else:
        st.caption(
            f"Foldseek {report['version']} at `{report['path']}` · {report['licence']} · "
            "installed by you, not carried by CloneOne."
        )

    database = st.selectbox(
        "Database to search",
        [name for name, _ in TARGET_DATABASES],
        key="structure_database_v2220",
        help="Downloaded once by Foldseek itself. CloneOne downloads nothing.",
    )
    chosen = dict(TARGET_DATABASES).get(database, "")
    if chosen:
        st.caption(chosen)
    st.caption(DATABASE_MISSING)

    from_sequence = st.checkbox(
        "Search from the amino-acid sequence, with no structure (ProstT5)",
        key="structure_prostt5_v2220",
        help=(
            "Foldseek can translate a plain sequence into its structural alphabet, so a "
            "construct with no model anywhere -- engineered, chimeric, or an insert with a "
            "tag on it -- can still be searched structurally. No structure is predicted."
        ),
    )
    if from_sequence:
        st.caption(PROSTT5_MISSING)
        st.warning(
            "A sequence query carries no alpha carbons, so Foldseek reports **no TM-score "
            "and no LDDT** in this mode. CloneOne does not ask for those columns rather "
            "than showing them empty."
        )

    fields = SEQUENCE_FIELDS if from_sequence else STRUCTURE_FIELDS
    command = easy_search_command(
        "query.fasta" if from_sequence else "model.pdb",
        database.split("/")[-1].lower(),
        "hits.tsv",
        "tmp",
        prostt5_model="weights" if from_sequence else None,
        fields=fields,
        executable=report["path"] or "foldseek",
    )
    with st.expander("The exact command CloneOne would run", expanded=False):
        st.code(" ".join(command), language="bash")
        st.caption(
            "Shown so that the search can be run, checked or scripted outside CloneOne, "
            "and so that nothing about it has to be taken on trust."
        )


def render_structure_evidence(document) -> None:
    """The whole panel. ``document`` is the protein on screen, or None."""

    st.caption(WHAT_THIS_IS)
    _confidence_section(document)
    st.divider()
    _homology_section(document)
    with st.expander("What this section is evidence of, and what it is not", expanded=False):
        for line in CONFIDENCE_LIMITATIONS:
            st.markdown(f"- {line}")
        for line in HOMOLOGY_LIMITATIONS:
            st.markdown(f"- {line}")
        for line in alphafold_db.LIMITATIONS:
            st.markdown(f"- {line}")
        st.markdown("**Sources**")
        for citation in CONFIDENCE_CITATIONS + HOMOLOGY_CITATIONS:
            st.markdown(f"- {citation}")
        for record in references(
            "jumper_2021", "varadi_2022", "ruff_pappu_2021", "van_kempen_2024", "prostt5_2024"
        ):
            target = record.doi and f"https://doi.org/{record.doi}" or record.url
            if target:
                st.markdown(f"- [{record.title}]({target})")
