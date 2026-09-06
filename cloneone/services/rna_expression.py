"""RNA-expression planning and user-supplied cassette assembly for CloneOne."""

from __future__ import annotations

import csv
import io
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
    SourceProvenance,
)
from cloneone.services.rna_analysis import EUKARYOTIC_DOMAIN, PROKARYOTIC_DOMAIN

RNA_OBJECTIVES = (
    "Produce RNA transcript",
    "Functional RNA expression",
    "Study RNA sequence / structure",
    "Mutational analysis",
    "RNA localization",
    "RNP assembly",
    "Ribosome incorporation",
    "Orthogonal RNA / ribosome system",
    "Transient expression",
    "Stable expression",
)

RNA_OPTIMIZATION_MODES = (
    "Preserve native RNA sequence (recommended)",
    "Expression-context optimization only",
    "Manual RNA sequence changes (advanced; no automatic mutation)",
)

PROKARYOTIC_RNA_HOSTS = {
    "E. coli K-12 / MG1655": "Native bacterial physiology and RNA-function studies",
    "E. coli BL21(DE3)": "T7-capable bacterial transcript-production context",
    "E. coli HT115(DE3)": "RNase-III-deficient T7 context commonly used for dsRNA production",
    "Bacillus subtilis": "Gram-positive bacterial RNA-expression context",
    "Other prokaryotic host": "User-defined bacterial/archaeal host; manual validation required",
}

EUKARYOTIC_RNA_HOSTS = {
    "HEK293T": "Highly transfectable human transient-expression context",
    "HEK293": "Human expression context",
    "HeLa": "Human nuclear/nucleolar and rRNA-focused research context",
    "K562": "Human hematopoietic context used in small-RNA/Pol-III studies",
    "CHO-K1": "Mammalian production/transfection context",
    "Saccharomyces cerevisiae": "Budding-yeast RNA-expression context",
    "Komagataella phaffii (Pichia pastoris)": "Yeast expression context; host-specific RNA rules require manual validation",
    "Sf9 / Sf21": "Insect-cell expression context",
    "High Five": "Insect-cell expression context",
    "Other eukaryotic host": "User-defined eukaryotic host; manual validation required",
}

RNA_EXPRESSION_REFERENCES = (
    ReferenceRecord(
        source_id="coria_2025_18s",
        title="The integrated stress response regulates 18S nonfunctional rRNA decay",
        citation="Coria AR et al. Molecular Cell 85 (2025)",
        url="https://www.cell.com/molecular-cell/fulltext/S1097-2765(25)00047-4",
    ),
    ReferenceRecord(
        source_id="ncbi_pgap_rna",
        title="NCBI Prokaryotic Genome Annotation Process — non-coding RNA",
        citation="NCBI RefSeq Prokaryotic Genome Annotation Pipeline",
        url="https://www.ncbi.nlm.nih.gov/refseq/annotation_prok/process/",
    ),
)


@dataclass(frozen=True)
class RNAExpressionRequest:
    domain: str
    rna_class: str
    subtype: str
    host: str
    objective: str
    optimization_mode: str = RNA_OPTIMIZATION_MODES[0]


def host_options(domain: str) -> tuple[str, ...]:
    if domain == PROKARYOTIC_DOMAIN:
        return tuple(PROKARYOTIC_RNA_HOSTS)
    if domain == EUKARYOTIC_DOMAIN:
        return tuple(EUKARYOTIC_RNA_HOSTS)
    raise ValueError(f"Unknown RNA expression domain: {domain}")


def _component(name: str, role: str, *, required: bool, rationale: str) -> dict[str, Any]:
    return {"name": name, "role": role, "required": required, "rationale": rationale}


def _prokaryotic_plan(req: RNAExpressionRequest) -> dict[str, Any]:
    subtype = req.subtype.casefold()
    rna_class = req.rna_class.casefold()
    functional = req.objective in {
        "Functional RNA expression",
        "RNP assembly",
        "Ribosome incorporation",
        "Orthogonal RNA / ribosome system",
    }
    if "16s" in subtype or "23s" in subtype or rna_class == "rrna":
        if functional:
            system = "Native bacterial RNAP / rrn-processing-aware architecture"
            compatibility = "Recommended with processing/assembly caveats"
            components = [
                _component("RNA promoter", "promoter", required=True, rationale="Use a host-compatible rRNA/RNAP promoter supplied or validated by the user."),
                _component("5′ precursor / processing context", "five_prime_context", required=True, rationale="Functional rRNA may require native-like precursor processing context."),
                _component("RNA gene", "rna_gene", required=True, rationale="The selected rRNA sequence."),
                _component("3′ precursor / processing context", "three_prime_context", required=True, rationale="Downstream context may participate in rRNA maturation."),
                _component("Transcription terminator", "terminator", required=True, rationale="Use a host-compatible termination element."),
            ]
        else:
            system = "T7-directed or host-RNAP RNA transcript production"
            compatibility = "Compatible for transcript-production objectives"
            components = [
                _component("RNA promoter", "promoter", required=True, rationale="T7 or host-compatible promoter, supplied by the user."),
                _component("RNA gene", "rna_gene", required=True, rationale="The RNA sequence to transcribe."),
                _component("Transcription terminator", "terminator", required=True, rationale="Use a transcription-system-compatible termination element."),
            ]
        polymerase = "Bacterial RNAP or T7 RNAP depending objective"
        warnings = [
            "Transcription of rRNA does not by itself demonstrate mature, modified or ribosome-incorporated rRNA.",
            "Do not codon-optimize rRNA.",
        ]
    elif rna_class == "trna":
        system = "Native tRNA transcription / processing context"
        polymerase = "Bacterial/archaeal RNAP"
        compatibility = "Recommended with tRNA-processing validation"
        components = [
            _component("RNA promoter / upstream context", "promoter", required=True, rationale="Use a host-compatible tRNA promoter/upstream region."),
            _component("5′ processing context", "five_prime_context", required=False, rationale="Include where required by the selected host/tRNA architecture."),
            _component("RNA gene", "rna_gene", required=True, rationale="Preserve the tRNA sequence and identity elements."),
            _component("3′ processing / termination context", "three_prime_context", required=True, rationale="tRNA maturation and termination are host/context dependent."),
        ]
        warnings = ["Do not codon-optimize tRNA; sequence changes can alter folding, processing or aminoacylation identity."]
    elif "dsrna" in subtype or "double" in subtype:
        system = "Opposing-T7 / dsRNA production architecture"
        polymerase = "T7 RNAP"
        compatibility = "Experimental / use a validated dsRNA host-system pairing"
        components = [
            _component("5′ T7-side promoter", "promoter", required=True, rationale="User-supplied promoter sequence."),
            _component("RNA target", "rna_gene", required=True, rationale="Target region transcribed into dsRNA."),
            _component("Opposing promoter / termination context", "three_prime_context", required=True, rationale="Architecture depends on the selected dsRNA vector/system."),
        ]
        warnings = ["HT115(DE3)-type RNase-III-deficient hosts are commonly used for dsRNA, but CloneOne does not bundle a vector sequence."]
    else:
        system = "Host-specific bacterial RNA expression"
        polymerase = "Bacterial/archaeal RNAP"
        compatibility = "Compatible with caveats"
        components = [
            _component("RNA promoter", "promoter", required=True, rationale="Use a host-appropriate promoter supplied by the user."),
            _component("RNA gene", "rna_gene", required=True, rationale="Functional RNA sequence."),
            _component("Termination / processing context", "terminator", required=True, rationale="Use a host-appropriate termination/processing element."),
        ]
        warnings = ["Confirm RNA-family-specific processing and localization requirements before experimental use."]
    return {
        "system": system,
        "polymerase": polymerase,
        "compatibility": compatibility,
        "components": components,
        "warnings": warnings,
    }


def _eukaryotic_plan(req: RNAExpressionRequest) -> dict[str, Any]:
    subtype = req.subtype.casefold()
    rna_class = req.rna_class.casefold()
    if any(token in subtype for token in ("18s", "5.8s", "28s")):
        system = "RNA polymerase I / pre-rRNA processing-compatible architecture"
        polymerase = "RNA polymerase I"
        compatibility = "Recommended for native-like cytosolic rRNA biogenesis"
        components = [
            _component("Species-compatible Pol-I promoter", "promoter", required=True, rationale="User-supplied Pol-I regulatory sequence."),
            _component("5′ ETS / precursor processing context", "five_prime_context", required=True, rationale="Mature rRNA is normally generated from precursor rRNA."),
            _component("RNA gene", "rna_gene", required=True, rationale="18S/5.8S/28S sequence."),
            _component("Downstream ITS / processing context", "three_prime_context", required=True, rationale="Use a validated processing context for the selected construct."),
            _component("Pol-I termination context", "terminator", required=True, rationale="Use a species-compatible termination element."),
        ]
        warnings = [
            "A CMV/Kozak/poly(A) protein-expression cassette is not the preferred native-like architecture for functional 18S/5.8S/28S biogenesis.",
            "Functional rRNA production also depends on nucleolar processing, modification and ribosome assembly.",
        ]
    elif "5s" in subtype or rna_class == "trna" or subtype in {"u6", "u6atac"}:
        system = "RNA polymerase III-aware architecture"
        polymerase = "RNA polymerase III"
        compatibility = "Recommended with RNA-subtype-specific promoter/processing validation"
        components = [
            _component("Pol-III-compatible promoter/context", "promoter", required=(rna_class != "trna"), rationale="U6/H1/7SK-type promoters are appropriate only for compatible short-RNA systems; tRNAs can contain internal promoter elements."),
            _component("RNA gene", "rna_gene", required=True, rationale="Preserve functional RNA sequence and internal elements."),
            _component("Pol-III-compatible termination / processing context", "terminator", required=True, rationale="Termination and maturation are RNA-subtype dependent."),
        ]
        warnings = ["Do not treat U6, H1 or 7SK as universal promoters for all non-coding RNAs."]
        if rna_class == "trna":
            warnings.append("tRNA sequence changes can alter A/B-box promoter elements, folding, processing and aminoacylation identity.")
    elif rna_class == "snrna":
        system = "snRNA-specific RNA polymerase II architecture"
        polymerase = "RNA polymerase II"
        compatibility = "Recommended for canonical U1/U2/U4/U5-type snRNAs"
        components = [
            _component("snRNA-compatible Pol-II promoter/context", "promoter", required=True, rationale="Use a validated subtype/host-compatible snRNA promoter."),
            _component("RNA gene", "rna_gene", required=True, rationale="snRNA sequence."),
            _component("snRNA 3′ processing context", "three_prime_context", required=True, rationale="Canonical snRNAs have specialized 3′-end formation."),
        ]
        warnings = ["U6/U6atac are Pol-III exceptions and should be routed to the Pol-III branch."]
    elif rna_class in {"lncrna", "mirna"}:
        system = "RNA polymerase II expression architecture"
        polymerase = "RNA polymerase II"
        compatibility = "Compatible with processing/localization caveats"
        components = [
            _component("Pol-II promoter", "promoter", required=True, rationale="Use a host/cell-line compatible user-supplied promoter."),
            _component("RNA precursor/gene", "rna_gene", required=True, rationale="Preserve processing and functional sequence where relevant."),
            _component("3′ processing / termination context", "terminator", required=True, rationale="Use a transcript-appropriate 3′ end architecture."),
        ]
        warnings = ["Plasmid overexpression may not reproduce endogenous locus-dependent or cis-regulatory lncRNA functions."]
    elif rna_class == "snorna":
        system = "snoRNA host-gene / processing-aware architecture"
        polymerase = "Usually Pol II host-transcript context; family dependent"
        compatibility = "Experimental / family-specific validation required"
        components = [
            _component("Validated host-transcript/promoter context", "promoter", required=True, rationale="Many snoRNAs depend on host-gene processing."),
            _component("RNA gene / processing unit", "rna_gene", required=True, rationale="snoRNA sequence plus required context."),
            _component("Processing / termination context", "terminator", required=True, rationale="Architecture is family and host dependent."),
        ]
        warnings = ["snoRNA function also requires correct nucleolar localization and snoRNP assembly."]
    elif "mitochond" in subtype:
        system = "Mitochondrial RNA expression"
        polymerase = "Mitochondrial transcription machinery"
        compatibility = "Insufficient evidence for a generic plasmid architecture"
        components = [_component("RNA gene", "rna_gene", required=True, rationale="Mitochondrial RNA sequence.")]
        warnings = ["CloneOne does not provide a generic nuclear-plasmid shortcut for authentic mitochondrial rRNA expression."]
    else:
        system = "Host- and RNA-class-specific eukaryotic RNA expression"
        polymerase = "Requires RNA-class assignment"
        compatibility = "Insufficient evidence / manual validation required"
        components = [_component("RNA gene", "rna_gene", required=True, rationale="Functional RNA sequence.")]
        warnings = ["Resolve RNA class and host-specific transcription/processing biology before building a construct."]
    return {
        "system": system,
        "polymerase": polymerase,
        "compatibility": compatibility,
        "components": components,
        "warnings": warnings,
    }


def plan_rna_expression(request: RNAExpressionRequest) -> ResultEnvelope:
    if request.domain not in {PROKARYOTIC_DOMAIN, EUKARYOTIC_DOMAIN}:
        raise ValueError("Select a prokaryotic or eukaryotic RNA expression domain.")
    if request.host not in host_options(request.domain):
        raise ValueError("The selected RNA expression host does not match the selected biological domain.")
    if request.objective not in RNA_OBJECTIVES:
        raise ValueError("Select a supported RNA expression objective.")
    if request.optimization_mode not in RNA_OPTIMIZATION_MODES:
        raise ValueError("Select a supported RNA optimization mode.")

    plan = _prokaryotic_plan(request) if request.domain == PROKARYOTIC_DOMAIN else _eukaryotic_plan(request)
    warnings = list(plan.pop("warnings"))
    if request.optimization_mode == RNA_OPTIMIZATION_MODES[2]:
        warnings.append("Manual RNA sequence changes are not applied automatically. Review conserved/structural positions before editing.")
    elif request.optimization_mode == RNA_OPTIMIZATION_MODES[1]:
        warnings.append("Expression-context optimization changes regulatory/processing architecture, not synonymous codons inside the RNA gene.")

    host_context = (PROKARYOTIC_RNA_HOSTS if request.domain == PROKARYOTIC_DOMAIN else EUKARYOTIC_RNA_HOSTS)[request.host]
    return ResultEnvelope(
        tool_id="rna_expression_cloning",
        method_version=__version__,
        input_ids=[],
        settings={
            "domain": request.domain,
            "rna_class": request.rna_class,
            "subtype": request.subtype,
            "host": request.host,
            "objective": request.objective,
            "optimization_mode": request.optimization_mode,
        },
        results={
            **plan,
            "host_context": host_context,
            "sequence_policy": "Preserve the RNA gene sequence by default; no CDS codon optimization is performed.",
        },
        warnings=warnings,
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="The RNA expression architecture was selected from explicit RNA-class, host and objective rules.",
                method="CloneOne literature-grounded RNA expression decision rules",
                limitations="The plan does not substitute for host-, vector- and RNA-family-specific experimental validation.",
            )
        ],
        references=list(RNA_EXPRESSION_REFERENCES),
        export_targets=["CSV", "DNA_FASTA when user-supplied cassette is generated"],
        handoff_targets=[],
    )


def _clean_dna(text: str) -> str:
    sequence = "".join(str(text or "").split()).upper().replace("U", "T")
    if sequence and any(base not in "ACGTN" for base in sequence):
        raise ValueError("RNA expression cassette components accept A/C/G/T/N nucleotide sequence only.")
    return sequence


def assemble_rna_expression_cassette(
    *,
    name: str,
    rna_sequence: str,
    component_sequences: dict[str, str],
    required_components: list[dict[str, Any]],
) -> SequenceDocument:
    """Concatenate only user-supplied regulatory/processing DNA plus the RNA gene."""
    provided = {key: _clean_dna(value) for key, value in component_sequences.items()}
    provided["rna_gene"] = _clean_dna(rna_sequence)
    if not provided["rna_gene"]:
        raise ValueError("An RNA gene sequence is required to build the cassette.")

    required_roles = {item["role"] for item in required_components if item.get("required")}
    missing = [role for role in required_roles if not provided.get(role)]
    if missing:
        raise ValueError("Provide the required user-supplied cassette component(s): " + ", ".join(missing))

    order = ("promoter", "five_prime_context", "rna_gene", "three_prime_context", "terminator")
    sequence_parts: list[str] = []
    features: list[dict[str, Any]] = []
    cursor = 0
    labels = {
        "promoter": "RNA promoter",
        "five_prime_context": "5' processing/leader context",
        "rna_gene": "RNA gene",
        "three_prime_context": "3' processing context",
        "terminator": "RNA transcription terminator",
    }
    feature_types = {
        "promoter": "promoter",
        "five_prime_context": "regulatory",
        "rna_gene": "ncRNA",
        "three_prime_context": "regulatory",
        "terminator": "terminator",
    }
    for role in order:
        part = provided.get(role, "")
        if not part:
            continue
        start = cursor
        cursor += len(part)
        sequence_parts.append(part)
        features.append(
            {
                "feature_id": f"rna-cassette-{role}",
                "type": feature_types[role],
                "label": labels[role],
                "start": start,
                "end": cursor,
                "strand": 1,
                "qualifiers": {"cloneone_source": ["user-supplied"]},
            }
        )
    sequence = "".join(sequence_parts)
    return SequenceDocument(
        name=name.strip() or "rna_expression_cassette",
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        topology="linear",
        source=SourceProvenance(method="CloneOne RNA Expression Cloning; user-supplied components only", parser_version=__version__),
        description="RNA expression cassette assembled from user-supplied regulatory/processing sequences and RNA gene DNA.",
        features=features,
        annotations={"component_source_policy": "user-supplied-only", "rna_sequence_preserved": True},
    )


def rna_expression_plan_csv(envelope: ResultEnvelope) -> str:
    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["CloneOne RNA Expression Cloning", __version__])
    for key, value in envelope.settings.items():
        writer.writerow([key.replace("_", " ").title(), value])
    writer.writerow(["Recommended system", envelope.results.get("system", "")])
    writer.writerow(["Polymerase", envelope.results.get("polymerase", "")])
    writer.writerow(["Compatibility", envelope.results.get("compatibility", "")])
    writer.writerow(["Host context", envelope.results.get("host_context", "")])
    writer.writerow(["Sequence policy", envelope.results.get("sequence_policy", "")])
    writer.writerow([])
    writer.writerow(["Component", "Role", "Required", "Rationale"])
    for component in envelope.results.get("components", []):
        writer.writerow([component.get("name", ""), component.get("role", ""), component.get("required", False), component.get("rationale", "")])
    for warning in envelope.warnings:
        writer.writerow(["Warning", warning])
    return output.getvalue()


def cassette_fasta(document: SequenceDocument) -> str:
    return f">{document.name} CloneOne_RNA_expression_cassette\n{document.sequence}\n"
