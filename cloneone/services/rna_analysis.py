"""Internal domain-aware RNA classification for CloneOne.

The service is deliberately conservative. It prioritizes imported sequence
annotations and uses only small transparent motif/length checks for a handful of
well-known RNA classes. It does not bundle Rfam, tRNA databases, reference
transcripts, or vector sequences. Optional ViennaRNA support is detected at
runtime and remains non-essential to the public application.
"""

from __future__ import annotations

import copy
import csv
import io
import math
import re
from dataclasses import dataclass
from typing import Any

from cloneone import __version__
from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
)
from cloneone.services.feature_coordinates import RNA_FEATURE_TYPES

PROKARYOTIC_DOMAIN = "Prokaryotic Analysis"
EUKARYOTIC_DOMAIN = "Eukaryotic Analysis"
RNA_DOMAINS = (PROKARYOTIC_DOMAIN, EUKARYOTIC_DOMAIN)

RNA_SOURCE_TAXA = ("Unknown", "Bacteria", "Archaea", "Eukaryote", "Mammal", "Yeast", "Insect", "Plant", "Alga", "Viral", "Synthetic", "Other")


def rna_source_domain(taxon):
    return PROKARYOTIC_DOMAIN if taxon in {"Bacteria", "Archaea"} else EUKARYOTIC_DOMAIN


def _domain_class_options(domain: str) -> tuple[str, ...]:
    # "Guide RNA" and "RNAi trigger" are engineered RNAs rather than native
    # families, so both domains offer them: an sgRNA is expressed in either.
    if domain == PROKARYOTIC_DOMAIN:
        return ("rRNA", "tRNA", "sRNA / ncRNA", "dsRNA", "mRNA", "Guide RNA", "RNAi trigger",
                "Other ncRNA / uncertain")
    return ("rRNA", "tRNA", "snRNA", "snoRNA", "miRNA", "lncRNA", "mRNA", "Guide RNA",
            "RNAi trigger", "Other ncRNA / uncertain")


def _domain_subtype_options(domain: str, rna_class: str) -> tuple[str, ...]:
    if domain == PROKARYOTIC_DOMAIN:
        return {
            "rRNA": ("16S / SSU rRNA", "23S / LSU rRNA", "5S rRNA", "Other rRNA"),
            "tRNA": ("tRNA", "Initiator tRNA", "Other tRNA"),
            "sRNA / ncRNA": ("Small regulatory RNA", "Antisense RNA", "tmRNA", "Riboswitch / ribozyme", "Other ncRNA"),
            "dsRNA": ("Double-stranded RNA",),
            "Guide RNA": ("sgRNA", "crRNA", "tracrRNA", "sgRNA scaffold"),
            "RNAi trigger": ("shRNA", "siRNA"),
            "mRNA": ("protein-coding transcript (mRNA)",),
        }.get(rna_class, ("Unresolved ncRNA",))
    return {
        "rRNA": ("18S / SSU rRNA", "5.8S rRNA", "28S / LSU rRNA", "25S / LSU rRNA", "5S rRNA", "Mitochondrial rRNA", "Other rRNA"),
        "tRNA": ("tRNA", "Mitochondrial tRNA", "Other tRNA"),
        "snRNA": ("U1", "U2", "U4", "U5", "U6", "U11", "U12", "U4atac", "U6atac", "Other snRNA"),
        "snoRNA": ("C/D box", "H/ACA box", "Other snoRNA"),
        "miRNA": ("pre-miRNA / miRNA precursor", "Other miRNA"),
        "lncRNA": ("lncRNA",),
        "Guide RNA": ("sgRNA", "crRNA", "tracrRNA", "sgRNA scaffold"),
        "RNAi trigger": ("shRNA", "siRNA"),
        "mRNA": ("protein-coding transcript (mRNA)",),
    }.get(rna_class, ("Unresolved ncRNA",))



def rna_category_options(taxon):
    """Taxon scopes manual choices; it is not evidence that a sequence has that identity."""
    if taxon == "Archaea":
        return ("rRNA", "tRNA", "sRNA / ncRNA", "snoRNA", "Other ncRNA / uncertain")
    if taxon == "Viral":
        return ("sRNA / ncRNA", "dsRNA", "miRNA", "lncRNA", "Other ncRNA / uncertain")
    if taxon in {"Unknown", "Synthetic", "Other"}:
        return tuple(dict.fromkeys(_domain_class_options(PROKARYOTIC_DOMAIN)+_domain_class_options(EUKARYOTIC_DOMAIN)))
    return _domain_class_options(rna_source_domain(taxon))


def rna_subtype_options(taxon, rna_class):
    if rna_class == "snoRNA":
        return ("C/D box", "H/ACA box", "Other snoRNA")
    if taxon in {"Unknown", "Synthetic", "Other"}:
        values=_domain_subtype_options(PROKARYOTIC_DOMAIN,rna_class)+_domain_subtype_options(EUKARYOTIC_DOMAIN,rna_class)
        return tuple(x for x in dict.fromkeys(values) if x != "Unresolved ncRNA") or ("Unresolved ncRNA",)
    domain=PROKARYOTIC_DOMAIN if rna_class in {"sRNA / ncRNA", "dsRNA"} else rna_source_domain(taxon)
    choices=_domain_subtype_options(domain,rna_class)
    return tuple(x for x in choices if x != "tmRNA") if taxon == "Archaea" else choices

RNA_REFERENCES = (
    ReferenceRecord(
        source_id="ncbi_pgap_rna",
        title="NCBI Prokaryotic Genome Annotation Process — non-coding RNA",
        citation="NCBI RefSeq Prokaryotic Genome Annotation Pipeline",
        url="https://www.ncbi.nlm.nih.gov/refseq/annotation_prok/process/",
    ),
    ReferenceRecord(
        source_id="trnascan_se_2",
        title="tRNAscan-SE 2.0: improved detection and functional classification of transfer RNA genes",
        citation="Chan PP et al. Nucleic Acids Research 49:9077-9096 (2021)",
        doi="10.1093/nar/gkab688",
        url="https://academic.oup.com/nar/article/49/16/9077/6355886",
    ),
    ReferenceRecord(
        source_id="viennarna_rnafold",
        title="ViennaRNA RNAfold documentation",
        citation="ViennaRNA Package",
        url="https://www.tbi.univie.ac.at/RNA/ViennaRNA/doc/html/tutorial/RNAfold.html",
    ),
    ReferenceRecord(
        source_id="rfam",
        title="Rfam RNA family database",
        citation="Rfam consortium",
        url="https://rfam.org/",
    ),
)

EUKARYOTIC_RRNA_REFERENCE = ReferenceRecord(
    source_id="coria_2025_18s",
    title="The integrated stress response regulates 18S nonfunctional rRNA decay",
    citation="Coria AR et al. Molecular Cell 85 (2025)",
    url="https://www.cell.com/molecular-cell/fulltext/S1097-2765(25)00047-4",
)

# Short diagnostic motifs are algorithm rules, not bundled biological records.
# They are intentionally insufficient on their own for a high-confidence call.
_PROK_16S_HEAD = "AGAGTTTGATCCTGGCTCAG"
_EUK_18S_HEAD = "TACCTGGTTGATCCTGCCAG"
# The invariant stem of the SpCas9 sgRNA scaffold, written as DNA.
_SPCAS9_SCAFFOLD_CORE = "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCG"


@dataclass(frozen=True)
class RnaCall:
    rna_class: str
    subtype: str
    confidence: str
    basis: str
    evidence_kind: EvidenceKind
    structural_rna_likely: bool = True


def _rna_string(sequence: str) -> str:
    return str(sequence or "").upper().replace("T", "U")


def _dna_string(sequence: str) -> str:
    return str(sequence or "").upper().replace("U", "T")


def _qualifier_values(feature: dict[str, Any], key: str) -> list[str]:
    values = (feature.get("qualifiers") or {}).get(key)
    if values is None:
        return []
    if not isinstance(values, (list, tuple)):
        values = [values]
    return [str(value).strip() for value in values if str(value).strip()]


def _feature_text(feature: dict[str, Any]) -> str:
    pieces = [str(feature.get("type") or ""), str(feature.get("label") or "")]
    qualifiers = feature.get("qualifiers") or {}
    for key in ("product", "gene", "note", "ncRNA_class", "standard_name", "label"):
        pieces.extend(_qualifier_values(feature, key))
    pieces.append(str(qualifiers))
    return " ".join(pieces).casefold()


def _document_text(document: SequenceDocument) -> str:
    return " ".join(
        [
            document.name,
            document.description,
            str(document.annotations),
            str(document.dbxrefs),
            *(str(_feature_text(feature)) for feature in document.features),
        ]
    ).casefold()


def _call_from_text(text: str, domain: str) -> RnaCall | None:
    """Interpret *scoped RNA feature* text. Labels alone never call this path."""
    text=text.casefold().replace('_',' ')
    def token(value):
        return re.search(r'(?<![a-z0-9.])'+re.escape(value)+r'(?![a-z0-9])',text) is not None
    def call(cls,subtype):
        return RnaCall(cls,subtype,'Moderate','Imported RNA feature annotation; not independently verified',EvidenceKind.IMPORTED_ANNOTATION)
    if 'mitochond' in text:
        if token('trna') or 'transfer rna' in text: return call('tRNA','Mitochondrial tRNA')
        if token('rrna') or 'ribosomal rna' in text: return call('rRNA','Mitochondrial rRNA')
    if token('tmrna') or 'transfer-messenger' in text: return call('tmRNA','tmRNA')
    if token('trna') or 'transfer rna' in text: return call('tRNA','tRNA')
    if token('snrna') or 'small nuclear rna' in text:
        for subtype in ('u12','u11','u6atac','u4atac','u1','u2','u4','u5','u6'):
            if token(subtype): return call('snRNA',subtype.upper())
        return call('snRNA','snRNA')
    if token('snorna') or 'small nucleolar rna' in text:
        return call('snoRNA','H/ACA box snoRNA' if 'h/aca' in text else 'C/D box snoRNA' if 'c/d' in text else 'snoRNA')
    if token('rrna') or 'ribosomal rna' in text:
        for subtype in ('5.8S','16S','18S','23S','25S','28S','5S'):
            if token(subtype.lower()):
                suffix=' / SSU rRNA' if subtype in ('16S','18S') else ' / LSU rRNA' if subtype in ('23S','25S','28S') else ' rRNA'
                return call('rRNA',subtype+suffix)
        return call('rRNA','rRNA')
    # An engineered RNA names itself in its annotation; these are read before the
    # generic ncRNA fallback, which would otherwise swallow them.
    if token('sgrna') or token('grna') or token('crrna') or token('tracrrna') \
            or 'guide rna' in text or 'single guide' in text:
        subtype='crRNA' if token('crrna') else 'tracrRNA' if token('tracrrna') else 'sgRNA'
        return call('Guide RNA',subtype)
    if token('shrna') or 'short hairpin' in text: return call('RNAi trigger','shRNA')
    if token('sirna') or 'small interfering' in text: return call('RNAi trigger','siRNA')
    if token('mirna') or token('microrna') or 'micro rna' in text or token('mir') \
            or re.search(r'(?<![a-z0-9])(?:pre-)?mir[-\s]?\d', text):
        precursor='pre-' in text or 'precursor' in text or 'hairpin' in text or 'stem-loop' in text
        return call('miRNA','pre-miRNA / miRNA precursor' if precursor else 'miRNA')
    for pattern,cls,subtype in [('riboswitch','Regulatory RNA','riboswitch'),('ribozyme','Ribozyme','ribozyme'),
                              ('lncrna','lncRNA','lncRNA'),('ncrna','Other ncRNA','non-protein-coding RNA')]:
        if token(pattern): return call(cls,subtype)
    if any(x in text for x in ('noncoding rna','non-coding rna','misc rna')): return call('Other ncRNA','non-protein-coding RNA')
    return None


def _annotation_call(document: SequenceDocument, domain: str) -> tuple[RnaCall | None, list[dict[str, Any]]]:
    relevant=[]; calls=[]
    for index,feature in enumerate(document.features):
        if str(feature.get('type','')).casefold() not in RNA_FEATURE_TYPES:
            continue
        call=_call_from_text(_feature_text(feature),domain)
        if call:
            relevant.append({'index':index+1,'type':feature.get('type'),'label':feature.get('label',''),
                'start':feature.get('start'),'end':feature.get('end'),'strand':feature.get('strand'),
                'classification':call.subtype,'source_record':document.record_id,'evidence':'imported annotation'})
            calls.append(call)
    # A genomic record with multiple genes is not itself a single RNA family.
    has_cds=any(str(f.get('type','')).casefold()=='cds' for f in document.features)
    if calls and not has_cds:
        # One RNA gene, or several features of one gene — a precursor and its
        # mature arms, a guide's spacer and its scaffold. A feature typed only
        # 'ncRNA' names no family, so it cannot outvote one that does: the arms
        # of a pre-miRNA are usually annotated that way.
        specific=[c for c in calls if c.rna_class!='Other ncRNA']
        considered=specific or calls
        if len({c.rna_class for c in considered})==1:
            precursor=next((c for c in considered if 'precursor' in c.subtype.casefold()),None)
            return precursor or considered[0],relevant
    return None,relevant


_UTR_TYPES={"5'utr","3'utr","five_prime_utr","three_prime_utr"}


def _transcript_call(document: SequenceDocument) -> RnaCall | None:
    """A coding transcript names itself: a CDS with a UTR either side of it.

    An mRNA record annotated this way was read as an unresolved biotype before,
    because every RNA family rule here looks at RNA-gene features and a CDS is
    not one. The call is made only on an RNA-alphabet record, so annotated
    genomic DNA keeps going down the genomic path.
    """

    if document.molecule_type is not MoleculeType.RNA:
        return None
    types=[str(feature.get('type','')).casefold() for feature in document.features]
    if 'cds' not in types:
        return None
    if not any(kind in _UTR_TYPES for kind in types):
        return None
    return RnaCall('mRNA','protein-coding transcript (mRNA)','Moderate',
                   'Imported CDS and UTR annotation on an RNA record; not independently verified',
                   EvidenceKind.IMPORTED_ANNOTATION,structural_rna_likely=False)


def _record_name_call(document: SequenceDocument) -> RnaCall | None:
    """What the record calls itself, for an RNA record carrying no annotation.

    A feature is evidence of a family; a name is not, so this is reported at Low
    confidence and its basis says where it came from. It beats returning
    'unresolved RNA biotype' for a record whose own description says siRNA, and
    it never overrides an annotation or a sequence signature.
    """

    if document.molecule_type is not MoleculeType.RNA:
        return None
    if any(str(feature.get('type','')).casefold() in RNA_FEATURE_TYPES
           for feature in document.features):
        return None
    call=_call_from_text(_document_text(document),'')
    if call is None:
        return None
    return RnaCall(call.rna_class,call.subtype,'Low',
                   "Taken from the record's own name or description; no annotation or sequence "
                   'signature supports it',
                   EvidenceKind.MOTIF_PREDICTION,structural_rna_likely=call.structural_rna_likely)


def _raw_sequence_call(document: SequenceDocument, domain: str) -> RnaCall | None:
    dna=_dna_string(document.sequence)
    # The SpCas9 tracrRNA scaffold is one fixed sequence, so finding it is a
    # sequence-level signature in the same sense as the rRNA heads below.
    if _SPCAS9_SCAFFOLD_CORE in dna:
        spacer=dna.split(_SPCAS9_SCAFFOLD_CORE,1)[0]
        subtype='sgRNA' if 17<=len(spacer)<=24 else 'sgRNA scaffold'
        return RnaCall('Guide RNA',subtype,'Moderate',
                       'Conserved SpCas9 tracrRNA scaffold found in the sequence',
                       EvidenceKind.MOTIF_PREDICTION,structural_rna_likely=True)
    motif,subtype=(_PROK_16S_HEAD,'16S / SSU rRNA candidate') if domain==PROKARYOTIC_DOMAIN else (_EUK_18S_HEAD,'18S / SSU rRNA candidate')
    if motif in dna[:100]:
        return RnaCall('rRNA',subtype,'Low','Short compatible motif only; family unresolved without model/alignment evidence',
                       EvidenceKind.MOTIF_PREDICTION,structural_rna_likely=False)
    return None

def _opposite_domain_signature(document: SequenceDocument, domain: str) -> str | None:
    dna = _dna_string(document.sequence)
    first_100 = dna[:100]
    if domain == PROKARYOTIC_DOMAIN and 1600 <= len(dna) <= 2300 and _EUK_18S_HEAD in first_100:
        return EUKARYOTIC_DOMAIN
    if domain == EUKARYOTIC_DOMAIN and 1200 <= len(dna) <= 1800 and _PROK_16S_HEAD in first_100:
        return PROKARYOTIC_DOMAIN
    return None


def _sequence_properties(document: SequenceDocument) -> dict[str, Any]:
    rna = _rna_string(document.sequence)
    canonical = [base for base in rna if base in "ACGU"]
    length = len(rna)
    canonical_length = len(canonical)
    gc = 0.0 if not canonical else 100.0 * (canonical.count("G") + canonical.count("C")) / canonical_length
    counts = {base: canonical.count(base) for base in "ACGU"}
    entropy = 0.0
    if canonical_length:
        for count in counts.values():
            if count:
                p = count / canonical_length
                entropy -= p * math.log2(p)
    return {
        "length_nt": length,
        "gc_percent": round(gc, 3),
        "canonical_fraction": round(canonical_length / length, 4) if length else 0.0,
        "composition": counts,
        "shannon_entropy_bits": round(entropy, 4),
        "input_molecule": document.molecule_type.value,
    }


def _expression_context(domain: str, call: RnaCall) -> dict[str, Any]:
    subtype = call.subtype.casefold()
    if domain == PROKARYOTIC_DOMAIN:
        if "16s" in subtype or "23s" in subtype or call.rna_class == "rRNA":
            return {
                "route": "RNA Expression Cloning",
                "transcription_context": "Bacterial RNAP/rrn context for native-like rRNA; T7 may be appropriate for transcript-production objectives",
                "processing_note": "Functional ribosome-related expression may require precursor processing, modification, folding and ribosomal assembly context.",
                "sequence_optimization": "Do not codon-optimize structural rRNA.",
            }
        if call.rna_class == "tRNA":
            return {
                "route": "RNA Expression Cloning",
                "transcription_context": "Native bacterial/archaeal tRNA transcription and processing context",
                "processing_note": "Preserve tRNA identity, processing and structural elements; specialized tRNA validation is recommended.",
                "sequence_optimization": "Do not codon-optimize tRNA.",
            }
        return {
            "route": "RNA Expression Cloning",
            "transcription_context": "Host- and RNA-class-specific bacterial transcription context",
            "processing_note": "Determine whether the objective is transcript production or functional cellular RNA.",
            "sequence_optimization": "Preserve functional RNA sequence by default.",
        }

    if "mitochond" in subtype:
        system = "Mitochondrial transcription/processing machinery; host-specific validation required"
    elif any(token in subtype for token in ("18s", "5.8s", "25s", "28s")):
        system = "RNA polymerase I / pre-rRNA processing context"
    elif "5s" in subtype or call.rna_class == "tRNA" or subtype in {"u6", "u6atac"}:
        system = "RNA polymerase III-aware context"
    elif call.rna_class in {"snRNA", "lncRNA", "miRNA"}:
        system = "RNA polymerase II-aware context unless subtype-specific biology indicates otherwise"
    elif call.rna_class == "snoRNA":
        system = "snoRNA host-gene/processing context; architecture is family dependent"
    else:
        system = "Host- and RNA-class-specific eukaryotic transcription context"
    return {
        "route": "RNA Expression Cloning",
        "transcription_context": system,
        "processing_note": "Functional expression may depend on processing, localization, RNA modification and RNP assembly.",
        "sequence_optimization": "Preserve functional RNA sequence by default; do not use CDS codon optimization.",
    }


def classify_rna_sequence(document: SequenceDocument, *, domain: str) -> ResultEnvelope:
    if domain not in RNA_DOMAINS:
        raise ValueError(f"Unknown RNA analysis domain: {domain}")
    if not isinstance(document, SequenceDocument):
        raise TypeError("RNA classification requires a SequenceDocument.")
    if document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}:
        raise ValueError("RNA classification accepts nucleotide DNA or RNA input.")
    if not document.is_valid or not document.sequence:
        raise ValueError("Resolve the nucleotide input validation errors before RNA analysis.")

    annotation_call, annotations = _annotation_call(document, domain)
    if annotation_call is None:
        annotation_call = _transcript_call(document)
    raw_call = _raw_sequence_call(document, domain)
    call = annotation_call or raw_call or _record_name_call(document)
    if call is None:
        if document.molecule_type is MoleculeType.RNA:
            call = RnaCall(
                "RNA-like / uncertain",
                "unresolved RNA biotype",
                "Low",
                "The input uses an RNA alphabet, but no supported family could be resolved without specialized family models/annotation",
                EvidenceKind.DIRECT_CALCULATION,
                structural_rna_likely=False,
            )
        else:
            call = RnaCall(
                "Uncertain",
                "no supported RNA-family call",
                "Low",
                "No imported RNA annotation or supported transparent RNA-family signature was found",
                EvidenceKind.DIRECT_CALCULATION,
                structural_rna_likely=False,
            )

    opposite = _opposite_domain_signature(document, domain)
    warnings: list[str] = []
    if opposite:
        warnings.append(
            f"Sequence characteristics are more compatible with {opposite}. Review the selected biological domain before RNA expression design."
        )
    if call.confidence in {"Low", "Moderate"} and annotation_call is None:
        warnings.append(
            "Raw-sequence classification is intentionally conservative. Validate family identity with curated annotation or specialized Rfam/Infernal/tRNAscan-SE analysis before experimental use."
        )
    if document.molecule_type is MoleculeType.DNA and call.rna_class not in {"Uncertain"}:
        warnings.append(
            "The input is DNA sequence encoding or containing an RNA feature; CloneOne reports the RNA biotype separately from the input molecule type."
        )

    evidence = [
        EvidenceRecord(
            kind=call.evidence_kind,
            statement=f"RNA classification: {call.rna_class} — {call.subtype} ({call.confidence} confidence).",
            method=call.basis,
            source_id=document.record_id if call.evidence_kind is EvidenceKind.IMPORTED_ANNOTATION else "cloneone_transparent_rna_rules",
            limitations=(
                "This public build does not bundle Rfam covariance models or tRNAscan-SE databases. "
                "Motif/length rules are screening evidence, not family-model confirmation."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement="RNA sequence composition and length were calculated directly from the supplied sequence.",
            method="CloneOne nucleotide composition calculation",
            limitations="Composition does not establish RNA family or function.",
        ),
    ]
    references = list(RNA_REFERENCES)
    if domain == EUKARYOTIC_DOMAIN:
        references.append(EUKARYOTIC_RRNA_REFERENCE)

    return ResultEnvelope(
        tool_id=("prokaryotic_rna_sequence_analysis" if domain == PROKARYOTIC_DOMAIN else "eukaryotic_rna_sequence_analysis"),
        method_version=__version__,
        input_ids=[document.record_id],
        settings={"domain": domain},
        results={
            "domain": domain,
            "classification": {
                "rna_class": call.rna_class,
                "subtype": call.subtype,
                "confidence": call.confidence,
                "basis": call.basis,
                "structural_rna_likely": call.structural_rna_likely,
            },
            "sequence_properties": _sequence_properties(document),
            "recognized_annotations": annotations,
            "expression_context": _expression_context(domain, call),
            "suggested_domain": opposite or domain,
            "structure": {
                "status": "not_run",
                "method": "Optional local ViennaRNA/RNAfold adapter",
            },
        },
        warnings=warnings,
        evidence=evidence,
        references=references,
        export_targets=["CSV"],
        handoff_targets=["RNA Expression Cloning"],
    )


def guardrail_document_from_record(
    sequence: str,
    legacy_record: dict | None = None,
) -> tuple[SequenceDocument | None, str]:
    """Build the document the RNA guardrail screens, and report lost record detail.

    Returns ``(document, note)``. Imported annotations are the screen's strongest
    evidence: an rRNA/tRNA feature raises the functional-RNA warning that the same
    gene's bare sequence does not. So a record that cannot be converted keeps whatever
    annotations remain usable and returns a note naming what was lost, rather than
    being replaced by its bare sequence in silence. ``note`` is empty when nothing was
    lost. Annotations are reused only when the record describes this exact sequence,
    because their coordinates would not otherwise apply.
    """
    from cloneone.services.sequence_io import document_from_legacy_record, document_from_sequence

    if not sequence:
        return None, ""
    salvaged_features: list[dict[str, Any]] = []
    note = ""
    if isinstance(legacy_record, dict):
        matched = False
        try:
            record = copy.deepcopy(legacy_record)
            selected = str(record.get("selected_sequence") or record.get("sequence") or "").upper()
            matched = bool(selected) and selected == str(sequence).upper()
            if matched:
                record["sequence"] = selected
                return document_from_legacy_record(
                    record, source_method="cloning_workflow_input"
                ), ""
        except Exception as exc:  # noqa: BLE001 - Report the lost detail instead of hiding it.
            # One malformed field must not cost the whole feature table.
            raw = legacy_record.get("features") if matched else None
            if isinstance(raw, (list, tuple)):
                salvaged_features = [dict(item) for item in raw if isinstance(item, dict)]
            note = (
                f"The imported record could not be read in full ({type(exc).__name__}). "
                + (
                    "Its annotations were kept for the RNA check, but other source detail was not."
                    if salvaged_features
                    else "The RNA check ran on the sequence alone, so an annotated RNA gene cannot be recognised."
                )
                + " Re-import the file before relying on this screen or on source coordinates."
            )
    text = str(sequence).upper()
    molecule = MoleculeType.RNA if "U" in text and "T" not in text else MoleculeType.DNA
    document = document_from_sequence(
        sequence,
        name="cloning_workflow_input",
        molecule_type=molecule,
        source_method="cloning_workflow_input",
    )
    if salvaged_features:
        document.features = salvaged_features
    return document, note


def lightweight_rna_detection(
    document: SequenceDocument,
    *,
    domain: str | None = None,
) -> dict[str, Any]:
    """Small guardrail used by CDS-oriented tools before they process input."""
    if not isinstance(document, SequenceDocument) or not document.sequence:
        return {
            "is_rna_like": False,
            "structural_rna_likely": False,
            "rna_class": "",
            "subtype": "",
            "confidence": "Low",
            "reason": "No sequence",
            "suggested_domain": domain or PROKARYOTIC_DOMAIN,
        }
    domains = (domain,) if domain in RNA_DOMAINS else RNA_DOMAINS
    calls: list[tuple[str, RnaCall]] = []
    for candidate_domain in domains:
        annotation_call, _ = _annotation_call(document, candidate_domain)
        call = annotation_call or _raw_sequence_call(document, candidate_domain)
        if call:
            calls.append((candidate_domain, call))
    if calls:
        # High annotation evidence outranks transparent motif screens.
        rank = {"High": 3, "Moderate": 2, "Low": 1}
        candidate_domain, call = max(calls, key=lambda item: rank.get(item[1].confidence, 0))
        return {
            "is_rna_like": True,
            "structural_rna_likely": call.structural_rna_likely,
            "rna_class": call.rna_class,
            "subtype": call.subtype,
            "confidence": call.confidence,
            "reason": call.basis,
            "suggested_domain": candidate_domain,
        }
    if document.molecule_type is MoleculeType.RNA:
        return {
            "is_rna_like": False,
            "structural_rna_likely": False,
            "rna_class": "RNA",
            "subtype": "unresolved RNA biotype",
            "confidence": "High molecule-type / unresolved biotype",
            "reason": "The input uses an RNA alphabet (U rather than T).",
            "suggested_domain": domain or PROKARYOTIC_DOMAIN,
        }
    return {
        "is_rna_like": False,
        "structural_rna_likely": False,
        "rna_class": "",
        "subtype": "",
        "confidence": "Low",
        "reason": "No supported RNA evidence detected",
        "suggested_domain": domain or PROKARYOTIC_DOMAIN,
    }


def viennarna_available() -> bool:
    try:
        import RNA  # type: ignore  # noqa: F401
    except Exception:
        return False
    return True


def predict_secondary_structure(sequence: str, **settings) -> dict[str, Any]:
    from cloneone.services.rna_folding import fold_rna
    return fold_rna(sequence,**settings)


def rna_analysis_csv(document: SequenceDocument, envelope: ResultEnvelope) -> str:
    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["CloneOne internal RNA classification", __version__])
    writer.writerow(["Sequence name", document.name])
    writer.writerow(["Input molecule", document.molecule_type.value])
    writer.writerow(["Length (nt)", document.length])
    classification = envelope.results.get("classification", {})
    for key, label in (
        ("rna_class", "RNA class"),
        ("subtype", "RNA subtype"),
        ("confidence", "Classification confidence"),
        ("basis", "Classification basis"),
    ):
        writer.writerow([label, classification.get(key, "")])
    props = envelope.results.get("sequence_properties", {})
    writer.writerow(["GC (%)", props.get("gc_percent", "")])
    writer.writerow(["Canonical nucleotide fraction", props.get("canonical_fraction", "")])
    writer.writerow(["Shannon entropy (bits)", props.get("shannon_entropy_bits", "")])
    expression = envelope.results.get("expression_context", {})
    writer.writerow(["Expression route", expression.get("route", "")])
    writer.writerow(["Transcription context", expression.get("transcription_context", "")])
    writer.writerow(["Processing note", expression.get("processing_note", "")])
    writer.writerow(["Sequence optimization", expression.get("sequence_optimization", "")])
    for warning in envelope.warnings:
        writer.writerow(["Warning", warning])
    return output.getvalue()
