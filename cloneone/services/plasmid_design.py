"""Host-aware deterministic plasmid design for CloneOne Stage 7."""

from __future__ import annotations

import hashlib
import json
import re
from copy import deepcopy
from dataclasses import dataclass, field
from typing import Any

from Bio.Seq import Seq

from cloneone import __version__
from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    FindingSeverity,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
    SourceProvenance,
)
from cloneone.services.parts_catalog import (
    CATALOG_RELEASE,
    HOST_CATEGORIES,
    PartRecord,
    get_part,
)
from cloneone.services.reference_vectors import reference_vector
from restriction_tools import restriction_sites

VECTOR_TYPES_BY_HOST = {
    "Bacterium": ("Plasmid", "Expression plasmid", "Phagemid"),
    "Yeast": ("Plasmid", "Expression plasmid", "Shuttle vector"),
    "Other eukaryotic expression host": ("Expression plasmid", "Shuttle vector", "Other compatible type"),
    "Mammalian cell line": ("Expression plasmid", "Viral vector", "Other compatible type"),
    "Insect cell line": ("Expression plasmid", "Viral vector", "Other compatible type"),
    "Plant": ("Expression plasmid", "Shuttle vector", "Viral vector"),
    "Phage-related system": ("Phagemid", "Viral vector", "Other compatible type"),
    "Other supported host": ("Plasmid", "Expression plasmid", "Other compatible type"),
}

ESSENTIAL_CATEGORIES = {
    "Plasmid": ("origin", "marker"),
    "Expression plasmid": ("origin", "marker", "promoter", "CDS", "terminator"),
    "Shuttle vector": ("origin", "marker"),
    "Phagemid": ("origin", "marker", "packaging signal"),
    "Viral vector": ("promoter", "CDS", "terminator", "packaging signal"),
    "Other compatible type": (),
}

COMMON_RESTRICTION_ENZYMES = (
    "EcoRI",
    "BamHI",
    "HindIII",
    "XhoI",
    "NotI",
    "NcoI",
    "NdeI",
    "PstI",
    "SalI",
    "KpnI",
    "SpeI",
    "XbaI",
    "BglII",
    "BsaI",
    "BsmBI",
)

IUPAC_DNA = frozenset("ACGTRYSWKMBDHVN")
CODING_CATEGORIES = frozenset(
    {"CDS", "tag", "signal peptide", "linker", "purification tag", "solubility fusion", "protein linker"}
)


@dataclass(frozen=True)
class DesignComponent:
    component_id: str
    name: str
    category: str
    sequence: str
    orientation: str = "forward"
    hosts: tuple[str, ...] = ()
    source: str = "user-supplied"
    source_url: str = ""
    evidence_status: str = "user-supplied sequence"
    limitations: str = ""
    warnings: str = ""

    def oriented_sequence(self) -> str:
        return (
            str(Seq(self.sequence).reverse_complement())
            if self.orientation == "reverse"
            else self.sequence
        )


@dataclass(frozen=True)
class DesignIssue:
    code: str
    message: str
    severity: FindingSeverity
    component_id: str = ""

    def to_dict(self) -> dict[str, str]:
        return {
            "code": self.code,
            "message": self.message,
            "severity": self.severity.value,
            "component_id": self.component_id,
        }


@dataclass
class PlasmidDesign:
    document: SequenceDocument
    envelope: ResultEnvelope
    features: list[dict[str, Any]]
    issues: list[DesignIssue] = field(default_factory=list)

    @property
    def has_errors(self) -> bool:
        return any(issue.severity is FindingSeverity.ERROR for issue in self.issues)


def compatible_vector_types(host: str) -> tuple[str, ...]:
    if host not in HOST_CATEGORIES:
        raise ValueError(f"Unknown host category: {host}")
    return VECTOR_TYPES_BY_HOST[host]


def _normalise_dna(sequence: str) -> str:
    value = re.sub(r"[\s\d]+", "", str(sequence or "")).upper()
    invalid = sorted(set(value) - IUPAC_DNA)
    if invalid:
        raise ValueError("DNA sequence contains unsupported symbols: " + ", ".join(invalid))
    if not value:
        raise ValueError("DNA sequence is required.")
    return value


def component_from_part(part: str | PartRecord, *, orientation: str = "forward") -> DesignComponent:
    record = get_part(part) if isinstance(part, str) else part
    if not record.sequence_available:
        raise ValueError(
            f"{record.name} is citation-only. Retrieve and verify the source sequence or enter a "
            "user-supplied sequence; CloneOne will not infer it."
        )
    if record.category == "vector":
        raise ValueError("A complete vector record must be selected as the backbone, not inserted as a part.")
    if orientation not in {"forward", "reverse"}:
        raise ValueError("Component orientation must be forward or reverse.")
    return DesignComponent(
        component_id=record.part_id,
        name=record.name,
        category=record.category,
        sequence=record.sequence,
        orientation=orientation,
        hosts=record.hosts,
        source=f"{record.source_accession} {record.source_coordinates}",
        source_url=record.source_url,
        evidence_status=record.evidence_status,
        limitations=record.limitations,
        warnings=record.warnings,
    )


def custom_component(
    *,
    name: str,
    category: str,
    sequence: str,
    orientation: str = "forward",
    hosts: tuple[str, ...] = (),
    source: str = "user-supplied",
) -> DesignComponent:
    if orientation not in {"forward", "reverse"}:
        raise ValueError("Component orientation must be forward or reverse.")
    safe_name = str(name or "").strip()
    if not safe_name:
        raise ValueError("Component name is required.")
    normalized = _normalise_dna(sequence)
    token = hashlib.sha256(
        f"{safe_name}|{category}|{normalized}|{orientation}".encode()
    ).hexdigest()[:12]
    return DesignComponent(
        component_id=f"custom-{token}",
        name=safe_name,
        category=str(category),
        sequence=normalized,
        orientation=orientation,
        hosts=tuple(hosts),
        source=str(source or "user-supplied"),
        evidence_status="user-supplied sequence; not curator verified",
        limitations="CloneOne has not independently verified the identity, function or rights status of this sequence.",
        warnings="Confirm sequence identity, provenance, permissions and experimental suitability before use.",
    )


def reference_vector_document(accession: str) -> SequenceDocument:
    vector = reference_vector(accession)
    features: list[dict[str, Any]] = []
    if accession == "J01749.1":
        features = [
            _feature("tet", "marker", 85, 1276, 1, "NCBI J01749.1 annotation"),
            _feature("ROP", "copy-number control", 1914, 2106, 1, "NCBI J01749.1 annotation"),
            _feature("replication origin annotation", "origin", 2534, 2535, 1, "NCBI J01749.1 annotation"),
            _feature("bla", "marker", 3292, 4153, -1, "NCBI J01749.1 annotation"),
        ]
    return SequenceDocument(
        name=vector.name,
        sequence=vector.sequence(),
        molecule_type=MoleculeType.DNA,
        topology="circular",
        source=SourceProvenance(
            method="bundled_reference_vector",
            filename=f"{accession}.fasta",
            format="FASTA",
            parser="CloneOne checksum-verified reference loader",
            parser_version=__version__,
            sha256=vector.sha256,
            size_bytes=vector.length,
            metadata={
                "accession": accession,
                "source_url": vector.source_url,
                "accessed_on": vector.accessed_on,
                "redistribution_status": vector.redistribution_status,
            },
        ),
        description=vector.description,
        features=features,
        annotations={"molecule_type": "DNA", "topology": "circular"},
        dbxrefs=[f"NCBI:{accession}"],
    )


def _feature(
    label: str,
    category: str,
    start: int,
    end: int,
    strand: int | None,
    source: str,
) -> dict[str, Any]:
    return {
        "feature_id": f"feature-{hashlib.sha1(f'{label}:{start}:{end}'.encode()).hexdigest()[:10]}",
        "label": label,
        "type": "CDS" if category in {"CDS", "marker", "copy-number control"} else "misc_feature",
        "category": category,
        "start": start,
        "end": end,
        "strand": strand,
        "parts": [{"start": start, "end": end, "strand": strand}],
        "qualifiers": {
            "label": [label],
            "cloneone_category": [category],
            "cloneone_source": [source],
        },
        "source": source,
    }


def _shift_backbone_features(
    features: list[dict[str, Any]], insertion_position: int, insertion_length: int
) -> tuple[list[dict[str, Any]], list[DesignIssue]]:
    shifted: list[dict[str, Any]] = []
    issues: list[DesignIssue] = []
    for source in deepcopy(features):
        start = int(source.get("start", 0))
        end = int(source.get("end", 0))
        if insertion_position <= start:
            start += insertion_length
            end += insertion_length
        elif start < insertion_position < end:
            end += insertion_length
            issues.append(
                DesignIssue(
                    "insertion-overlaps-feature",
                    f"Insertion position interrupts source feature '{source.get('label', source.get('type', 'feature'))}'.",
                    FindingSeverity.WARNING,
                    str(source.get("feature_id", "")),
                )
            )
        source["start"] = start
        source["end"] = end
        parts = []
        for original_part in source.get("parts") or []:
            part = dict(original_part)
            part_start = int(part.get("start", start))
            part_end = int(part.get("end", end))
            if insertion_position <= part_start:
                part_start += insertion_length
                part_end += insertion_length
            elif part_start < insertion_position < part_end:
                part_end += insertion_length
            part["start"] = part_start
            part["end"] = part_end
            parts.append(part)
        if parts:
            source["parts"] = parts
        shifted.append(source)
    return shifted, issues


def _essential_categories(vector_type: str, host: str) -> tuple[str, ...]:
    required = list(ESSENTIAL_CATEGORIES.get(vector_type, ()))
    if vector_type == "Expression plasmid" and host in {
        "Bacterium",
        "Yeast",
        "Other eukaryotic expression host",
        "Mammalian cell line",
        "Insect cell line",
        "Plant",
    }:
        required.append("RBS/Kozak")
    return tuple(dict.fromkeys(required))


def _repeat_issues(sequence: str) -> list[DesignIssue]:
    issues: list[DesignIssue] = []
    if re.search(r"A{9,}|C{9,}|G{9,}|T{9,}", sequence):
        issues.append(
            DesignIssue(
                "long-homopolymer",
                "A homopolymer of at least nine bases was detected; verify synthesis and sequencing stability.",
                FindingSeverity.WARNING,
            )
        )
    seen: dict[str, int] = {}
    for index in range(max(0, len(sequence) - 23)):
        kmer = sequence[index : index + 24]
        seen[kmer] = seen.get(kmer, 0) + 1
    repeated = sum(count >= 3 for count in seen.values())
    if repeated:
        issues.append(
            DesignIssue(
                "repeated-sequence",
                f"Detected {repeated} distinct 24-base sequence(s) occurring at least three times; recombination or assembly risk may increase.",
                FindingSeverity.WARNING,
            )
        )
    return issues


def _validate_design(
    *,
    backbone: SequenceDocument,
    host: str,
    vector_type: str,
    components: list[DesignComponent],
    features: list[dict[str, Any]],
    sequence: str,
    insertion_position: int,
    topology: str,
    design_context: dict[str, Any],
) -> list[DesignIssue]:
    issues: list[DesignIssue] = []
    if host not in HOST_CATEGORIES:
        issues.append(DesignIssue("unknown-host", f"Unknown host category: {host}", FindingSeverity.ERROR))
    elif vector_type not in compatible_vector_types(host):
        issues.append(
            DesignIssue(
                "incompatible-vector-type",
                f"{vector_type} is not enabled for {host} in this catalog release.",
                FindingSeverity.ERROR,
            )
        )
    if not 0 <= insertion_position <= backbone.length:
        issues.append(
            DesignIssue(
                "invalid-insertion-position",
                f"Insertion position must be between 0 and {backbone.length}.",
                FindingSeverity.ERROR,
            )
        )
    categories = [str(feature.get("category") or "") for feature in features]
    essential = list(_essential_categories(vector_type, host))
    if design_context.get("cargo_mode") == "Multiple cloning site" and "CDS" in essential:
        essential.remove("CDS")
    for category in essential:
        if category not in categories:
            issues.append(
                DesignIssue(
                    "missing-essential-component",
                    f"No {category} component is annotated for this {vector_type} design.",
                    FindingSeverity.ERROR,
                )
            )
    for component in components:
        if component.hosts and host not in component.hosts:
            issues.append(
                DesignIssue(
                    "host-incompatibility",
                    f"{component.name} is catalogued for {', '.join(component.hosts)}, not {host}.",
                    FindingSeverity.ERROR,
                    component.component_id,
                )
            )
        if component.category in CODING_CATEGORIES and len(component.sequence) % 3:
            issues.append(
                DesignIssue(
                    "coding-frame-length",
                    f"{component.name} length is not divisible by three; verify its reading frame and junctions.",
                    FindingSeverity.WARNING,
                    component.component_id,
                )
            )
        if set(component.sequence) - frozenset("ACGT"):
            issues.append(
                DesignIssue(
                    "ambiguous-component",
                    f"{component.name} contains ambiguous IUPAC bases; physical sequence identity is unresolved.",
                    FindingSeverity.WARNING,
                    component.component_id,
                )
            )
    if categories.count("origin") > 1:
        issues.append(
            DesignIssue(
                "duplicate-origins",
                "Multiple origins are annotated; verify replication compatibility and copy-number control.",
                FindingSeverity.WARNING,
            )
        )
    if categories.count("marker") > 1:
        issues.append(
            DesignIssue(
                "multiple-markers",
                "Multiple selectable markers are annotated; verify that selection systems do not conflict.",
                FindingSeverity.WARNING,
            )
        )
    if vector_type == "Viral vector" and "viral-specific" not in categories:
        issues.append(
            DesignIssue(
                "viral-system-incomplete",
                "No viral-specific component is annotated. CloneOne cannot establish vector-system completeness or biosafety.",
                FindingSeverity.ERROR,
            )
        )
    if len(sequence) > 30_000:
        issues.append(
            DesignIssue(
                "large-vector",
                f"The assembled design is {len(sequence):,} bp; verify propagation, delivery and assembly limits for the chosen system.",
                FindingSeverity.WARNING,
            )
        )
    site_counts = {
        enzyme: len(restriction_sites(sequence, enzyme, circular=topology == "circular"))
        for enzyme in COMMON_RESTRICTION_ENZYMES
    }
    multiple_cutters = [enzyme for enzyme, count in site_counts.items() if count > 1]
    if multiple_cutters:
        issues.append(
            DesignIssue(
                "common-restriction-sites",
                "Multiple sites occur for common enzymes: " + ", ".join(multiple_cutters) + ".",
                FindingSeverity.INFO,
            )
        )
    issues.extend(_repeat_issues(sequence))
    if design_context.get("promoter_system") == "T7" and not design_context.get(
        "t7_rna_polymerase_available"
    ):
        issues.append(
            DesignIssue(
                "t7-system-incomplete",
                "A T7 promoter was selected without confirming a compatible source of T7 RNA polymerase.",
                FindingSeverity.ERROR,
            )
        )
    assembly_method = str(design_context.get("assembly_method") or "")
    for enzyme in design_context.get("mcs_enzymes") or []:
        site_count = len(restriction_sites(sequence, enzyme, circular=topology == "circular"))
        if site_count != 1:
            issues.append(
                DesignIssue(
                    "mcs-site-not-unique",
                    f"{enzyme} occurs {site_count} times in the complete design; an intended MCS site should be unique unless the plan explicitly accounts for every occurrence.",
                    FindingSeverity.ERROR,
                )
            )
    if design_context.get("mcs_in_frame"):
        mcs_components = [component for component in components if component.category == "MCS/assembly"]
        if mcs_components and len(mcs_components[0].sequence) % 3:
            issues.append(
                DesignIssue(
                    "mcs-frame-length",
                    "The selected MCS is marked as an in-frame protein-fusion junction but its length is not divisible by three.",
                    FindingSeverity.ERROR,
                    mcs_components[0].component_id,
                )
            )
    if assembly_method == "Golden Gate" and not design_context.get("type_iis_enzyme"):
        issues.append(
            DesignIssue(
                "golden-gate-enzyme-missing",
                "Golden Gate assembly requires an explicitly selected Type IIS enzyme.",
                FindingSeverity.ERROR,
            )
        )
    if assembly_method == "Gibson Assembly" and not design_context.get("overlap_length"):
        issues.append(
            DesignIssue(
                "gibson-overlap-missing",
                "Gibson Assembly requires an explicit planned overlap length.",
                FindingSeverity.ERROR,
            )
        )
    return issues


def assemble_plasmid(
    backbone: SequenceDocument,
    *,
    design_name: str,
    host: str,
    vector_type: str,
    insertion_position: int,
    components: list[DesignComponent],
    topology: str = "circular",
    design_context: dict[str, Any] | None = None,
) -> PlasmidDesign:
    """Insert explicitly ordered components and return a typed, auditable design."""
    if not isinstance(backbone, SequenceDocument):
        raise TypeError("Design Plasmid requires a SequenceDocument backbone.")
    if backbone.molecule_type is not MoleculeType.DNA or not backbone.is_valid:
        raise ValueError("The backbone must be a valid DNA sequence.")
    if not 0 <= int(insertion_position) <= backbone.length:
        raise ValueError(f"Insertion position must be between 0 and {backbone.length}.")
    if topology not in {"circular", "linear"}:
        raise ValueError("Topology must be circular or linear.")
    if not components:
        raise ValueError("Add at least one explicit component before assembling a design.")
    context = dict(design_context or {})
    component_sequences = [component.oriented_sequence() for component in components]
    cassette = "".join(component_sequences)
    position = int(insertion_position)
    assembled_sequence = backbone.sequence[:position] + cassette + backbone.sequence[position:]
    shifted_features, issues = _shift_backbone_features(
        backbone.features, position, len(cassette)
    )
    component_features: list[dict[str, Any]] = []
    cursor = position
    for component, sequence in zip(components, component_sequences, strict=True):
        end = cursor + len(sequence)
        component_features.append(
            _feature(
                component.name,
                component.category,
                cursor,
                end,
                -1 if component.orientation == "reverse" else 1,
                component.source,
            )
        )
        cursor = end
    features = shifted_features + component_features
    issues.extend(
        _validate_design(
            backbone=backbone,
            host=host,
            vector_type=vector_type,
            components=components,
            features=features,
            sequence=assembled_sequence,
            insertion_position=position,
            topology=topology,
            design_context=context,
        )
    )
    safe_name = str(design_name or "").strip() or f"{backbone.name}_design"
    document = SequenceDocument(
        name=safe_name,
        sequence=assembled_sequence,
        molecule_type=MoleculeType.DNA,
        topology=topology,
        source=SourceProvenance(
            method="deterministic_plasmid_design",
            format="in-memory",
            parser="CloneOne Design Plasmid",
            parser_version=__version__,
            sha256=hashlib.sha256(assembled_sequence.encode("ascii")).hexdigest(),
            size_bytes=len(assembled_sequence),
            metadata={
                "backbone_record_id": backbone.record_id,
                "catalog_release": CATALOG_RELEASE,
                "host": host,
                "vector_type": vector_type,
                "topology": topology,
                "design_context": context,
                "storage": "session-memory-only",
            },
        ),
        description=f"CloneOne deterministic design from {backbone.name}",
        features=features,
        annotations={
            "molecule_type": "DNA",
            "topology": topology,
            "comment": (
                f"Designed in memory with CloneOne {__version__}; catalog {CATALOG_RELEASE}. "
                "Not experimentally validated."
            ),
        },
        dbxrefs=list(backbone.dbxrefs),
    )
    envelope = ResultEnvelope(
        tool_id="design_plasmid",
        method_version=__version__,
        input_ids=[backbone.record_id],
        settings={
            "host": host,
            "vector_type": vector_type,
            "insertion_position_0b": position,
            "catalog_release": CATALOG_RELEASE,
            "component_order": [component.component_id for component in components],
            "topology": topology,
            "design_context": context,
        },
        results={
            "design_name": safe_name,
            "backbone_name": backbone.name,
            "backbone_length": backbone.length,
            "inserted_length": len(cassette),
            "assembled_length": document.length,
            "assembled_sha256": document.source.sha256,
            "feature_count": len(features),
            "components": [
                {
                    "component_id": component.component_id,
                    "name": component.name,
                    "category": component.category,
                    "orientation": component.orientation,
                    "length": len(component.sequence),
                    "source": component.source,
                    "source_url": component.source_url,
                    "evidence_status": component.evidence_status,
                    "limitations": component.limitations,
                    "warnings": component.warnings,
                }
                for component in components
            ],
            "issues": [issue.to_dict() for issue in issues],
            "status": (
                "blocked"
                if any(issue.severity is FindingSeverity.ERROR for issue in issues)
                else "requires-review"
            ),
        },
        warnings=[
            "This is an in-silico assembly plan, not experimental validation or a biosafety assessment.",
            "Catalog compatibility is a rule-based screen; host performance and construct stability require experimental verification.",
        ],
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Sequence assembly, feature coordinates, length, checksum and restriction-site counts were calculated deterministically.",
                method="Ordered string insertion using 0-based half-open coordinates",
            ),
            EvidenceRecord(
                kind=EvidenceKind.DATABASE_ANNOTATION,
                statement="Catalog identity, source, compatibility and limitations are versioned application records with an explicit review status.",
                method=f"CloneOne biological-parts catalog {CATALOG_RELEASE}",
                limitations=(
                    "Independent curator approval is pending; database annotations and compatibility "
                    "rules are not experimental proof."
                ),
            ),
        ],
        references=[
            ReferenceRecord(
                source_id="ncbi-data-policy",
                title="NCBI data usage policies and disclaimers",
                url="https://www.ncbi.nlm.nih.gov/home/about/policies/",
                accessed_on="2026-08-28",
            )
        ],
        export_targets=["GenBank", "FASTA", "CSV", "JSON", "SVG"],
        handoff_targets=["Plasmid Mapper", "Find Restriction Sites & Map", "Design Primers", "AI Review"],
    )
    return PlasmidDesign(document=document, envelope=envelope, features=features, issues=issues)


def design_fasta(design: PlasmidDesign) -> str:
    return f">{design.document.name} {design.document.topology} CloneOne_{__version__}\n{design.document.sequence}\n"


def design_json(design: PlasmidDesign) -> str:
    payload = design.envelope.to_dict()
    payload["sequence_document"] = design.document.to_dict()
    return json.dumps(payload, indent=2, sort_keys=True) + "\n"
