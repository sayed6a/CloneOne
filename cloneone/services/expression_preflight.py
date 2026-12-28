"""Inspect actual input before architecture or synonymous design is changed."""
from Bio.Seq import Seq

from cloneone.legacy.sequence_utils import coding_boundary_summary
from cloneone.services.protein_dna_design import analyze_coding_dna
from cloneone.services.protein_profiling import profile_protein_expression
from cloneone.services.sequence_io import sequence_metadata


def inspect_expression_input(sequence, *, donor_group, recipient, source_record=None):
    seq = "".join(str(sequence).split()).upper()
    record = source_record or {}
    findings = []
    blockers = []
    code = int(recipient.get("genetic_code", 1))
    boundary = coding_boundary_summary(seq, genetic_code=code)
    if not seq or boundary["unresolved_symbols"] or not boundary["in_frame"]:
        blockers.append("Select a complete unambiguous CDS in coding orientation before optimization.")
    if boundary["internal_stop_positions"]:
        blockers.append("Internal translation stops are present. Check the genetic code, strand and transcript/CDS before optimization.")
    features = record.get("features") or []
    source_codes=set()
    for feature in [record['selected_feature']] if isinstance(record.get('selected_feature'),dict) else features:
        if str(feature.get('type','')).lower()=='cds':
            value=(feature.get('qualifiers') or {}).get('transl_table',[])
            value=value if isinstance(value,(list,tuple)) else [value]
            source_codes.update(int(v) for v in value if str(v).isdigit())
    if source_codes-set((1,11)):
        blockers.append('Imported CDS annotations use a different genetic code. Resolve the source protein in Protein Sequence Analysis and redesign its DNA for the recipient code before GOI optimization.')
    annotation_stale = bool(record.get("annotation_warning"))
    selected = record.get("selected_feature")
    genomic_input = seq == str(record.get("sequence", "")).upper() and not selected and not annotation_stale
    if genomic_input and any(str(f.get("type", "")).lower() == "intron" or
        (str(f.get("type", "")).lower() == "cds" and len(f.get("parts") or []) > 1) for f in features):
        blockers.append("Imported annotations identify introns or a split CDS in this genomic input. Use Basic Tools → Eukaryotic Analysis to select the spliced coding product first.")
    metadata = sequence_metadata(record)
    source_taxonomy = " ".join((record.get("annotations") or {}).get("taxonomy", []))
    known_euk = any(t in source_taxonomy for t in ("Eukaryota", "Metazoa", "Fungi", "Viridiplantae"))
    known_prok = any(t in source_taxonomy for t in ("Bacteria", "Archaea"))
    donor_prok = donor_group in {"Bacterium", "Bacteriophage", "Cyanophage"}
    donor_euk = donor_group in {"Fungus", "Yeast", "Alga", "Plant", "Insect", "Mammal", "Other eukaryote"}
    if (known_euk and donor_prok) or (known_prok and donor_euk):
        findings.append({"Feature":"Source-label conflict", "Interpretation":"Imported taxonomy conflicts with the donor selection. Inspect the source/CDS; sequence motifs alone cannot determine the organism."})
    if not boundary.get("complete_cds_candidate"):
        findings.append({"Feature":"CDS boundaries", "Interpretation":"One or both complete CDS boundaries are unconfirmed. No bases have been added or reversed."})
    if annotation_stale:
        findings.append({"Feature":"Edited annotated sequence", "Interpretation":"The sequence was edited after import; old feature coordinates cannot establish introns or product boundaries."})
    profile = None
    dna = []
    if len(seq)>60_000:
        blockers.append('GOI pre-optimization protein screening is bounded to 20,000 residues. Select the intended CDS or a validated protein domain; do not submit a whole genome as one expression product.')
    if seq and not blockers:
        protein = str(Seq(seq).translate(table=code)).removesuffix("*")
        profile = profile_protein_expression(protein, domain="prokaryotic" if donor_prok else "eukaryotic",
            origin=donor_group, host=recipient["name"])
        # Screen both regulatory contexts irrespective of the user's donor label.
        for system in ("prokaryotic", "eukaryotic"):
            checked = analyze_coding_dna(protein, seq, genetic_code=code, domain=system)
            dna.extend(dict(row, Context=system) for row in checked["findings"])
        signal = profile["features"].get("signal_peptide_candidate")
        if signal:
            findings.append({"Feature":"Existing N-terminal signal / anchor candidate", "Sequence":signal["sequence"],
                "Interpretation":"A hydrophobic N-terminal region is already present. Confirm signal identity/cleavage and recipient compatibility before adding or replacing a leader."})
        if any("Splice" in row["Feature"] or "acceptor" in row["Feature"] for row in dna):
            findings.append({"Feature":"Splice-like sequence context", "Interpretation":"Short regulatory motifs were found. They do not prove an intron or eukaryotic origin; inspect annotated transcripts when available."})
    return dict(status="BLOCKED" if blockers else "READY WITH REVIEW" if findings else "READY",
        blockers=blockers, findings=findings, boundary=boundary, profile=profile, dna_findings=dna,
        donor_label=donor_group, input_identity=metadata, recipient=recipient,
        scope="Input screens precede optimization. They cannot eliminate all false positives or false negatives, infer introns reliably from short motifs, or establish soluble yield.")
