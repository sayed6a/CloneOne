"""Host-aware deterministic plasmid design for CloneOne Stage 7."""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Mapping, Sequence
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
from cloneone.legacy.restriction_tools import restriction_sites
from cloneone.services.keyword_match import keyword_pattern

HOST_CATEGORIES = (
    "Bacterium",
    "Yeast",
    "Other eukaryotic expression host",
    "Mammalian cell line",
    "Insect cell line",
    "Plant",
    "Phage-related system",
    "Other supported host",
)

PART_CATEGORIES = (
    "origin",
    "marker",
    "promoter",
    "operator/regulation",
    "RBS/Kozak",
    "MCS/assembly",
    "CDS",
    "terminator",
    "polyA",
    "tag",
    "purification tag",
    "solubility fusion",
    "protein linker",
    "DNA spacer",
    "signal peptide",
    "linker",
    "reporter",
    "localization signal",
    "recombination site",
    "T-DNA border",
    "CRISPR component",
    "regulatory RNA",
    "copy-number control",
    "packaging signal",
    "viral-specific",
    "user-defined",
)

VECTOR_TYPES_BY_HOST = {
    "Bacterium": ("Plasmid", "Expression plasmid", "Phagemid"),
    "Yeast": ("Plasmid", "Expression plasmid", "Shuttle vector"),
    "Other eukaryotic expression host": (
        "Expression plasmid",
        "Shuttle vector",
        "Other compatible type",
    ),
    "Mammalian cell line": ("Expression plasmid", "Viral vector", "Other compatible type"),
    "Insect cell line": ("Expression plasmid", "Viral vector", "Other compatible type"),
    "Plant": ("Expression plasmid", "Shuttle vector", "Viral vector"),
    "Phage-related system": ("Phagemid", "Viral vector", "Other compatible type"),
    "Other supported host": ("Plasmid", "Expression plasmid", "Other compatible type"),
}

ESSENTIAL_CATEGORIES = {
    "Plasmid": ("origin", "marker"),
    # A GOI is optional.  Expression backbones still need propagation,
    # selection, transcriptional control and a termination/polyadenylation
    # boundary before an assembly can be considered structurally ready.
    #
    # A multiple cloning site is not in that list.  It is the junction one
    # cloning method uses: Gibson joins on homology overlaps and Golden Gate
    # on Type IIS overhangs, and neither needs a polylinker to insert into.
    # An MCS is therefore required only where the plan actually cuts into
    # one -- see ``mcs_is_required``.
    "Expression plasmid": ("origin", "marker", "promoter", "terminator"),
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
    {
        "CDS",
        "tag",
        "signal peptide",
        "linker",
        "purification tag",
        "solubility fusion",
        "protein linker",
    }
)
HOST_ROLE_COMPONENT_CATEGORIES = frozenset({"origin", "marker", "copy-number control"})

PLASMID_DESIGN_REFERENCES = (
    ReferenceRecord(
        source_id="tomizawa_colE1_1984",
        title="Control of ColE1 plasmid replication",
        citation="Tomizawa J, Som T. Cell 38(3):871–878 (1984)",
        doi="10.1016/0092-8674(84)90282-4",
        url="https://pubmed.ncbi.nlm.nih.gov/6207935/",
    ),
    ReferenceRecord(
        source_id="deshpande_newlon_1992_ars",
        title="The ARS consensus sequence is required for chromosomal origin function in Saccharomyces cerevisiae",
        citation="Deshpande AM, Newlon CS. Mol Cell Biol 12(10):4305–4313 (1992)",
        doi="10.1128/mcb.12.10.4305-4313.1992",
        url="https://pubmed.ncbi.nlm.nih.gov/1406623/",
    ),
    ReferenceRecord(
        source_id="hung_kang_kieff_2001_orip",
        title="Maintenance of EBV oriP-based episomes requires EBV-encoded EBNA-1 chromosome-binding domains",
        citation="Hung SC et al. Proc Natl Acad Sci USA 98(4):1865–1870 (2001)",
        doi="10.1073/pnas.031584698",
        url="https://pubmed.ncbi.nlm.nih.gov/11172042/",
    ),
    ReferenceRecord(
        source_id="heldens_1997_baculovirus_p10",
        title="Generation of a p10-based baculovirus expression vector",
        citation="Heldens JG et al. J Virol Methods 68(1):57–63 (1997)",
        doi="10.1016/S0166-0934(97)00109-2",
        url="https://pubmed.ncbi.nlm.nih.gov/9395140/",
    ),
    ReferenceRecord(
        source_id="bevan_1984_binary_agrobacterium",
        title="Binary Agrobacterium vectors for plant transformation",
        citation="Bevan M. Nucleic Acids Res 12(22):8711–8721 (1984)",
        doi="10.1093/nar/12.22.8711",
        url="https://pubmed.ncbi.nlm.nih.gov/6095209/",
    ),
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


_MODULE_KEYWORDS: tuple[tuple[str, tuple[str, ...]], ...] = (
    (
        "origin",
        (
            "rep_origin",
            "origin",
            "ori",
            "replicon",
            "ars",
            "centromere",
            "cen/ars",
            "cole1",
            "p15a",
            "pbr322",
            "puc",
            "pmb1",
            "pbb",
            "psc101",
            "r6k",
            "rk2",
            "oriv",
            "f1 ori",
            "pvs1",
            "psa",
            "pbin",
            "pbi",
            "pgreen",
            "2µ",
            "2u",
            "2-micron",
            "sv40 ori",
            "sv40 replication",
            "ebv orip",
            "orip",
            "bpv ori",
            "papillomavirus ori",
            "s/mar",
            "scaffold attachment",
            "baculovirus ori",
            "baculovirus origin",
            "insect ori",
            "acmnpv ori",
            "pti",
            "pri",
            "agrobacterium replicon",
        ),
    ),
    (
        "marker",
        (
            "marker",
            "selection",
            "resistance",
            "ampicillin",
            "kanamycin",
            "hygromycin",
            "puromycin",
            "zeocin",
            "blasticidin",
            "nptii",
            "npt ii",
            "bla",
            "ampr",
            "kanr",
            "hygro",
            "puro",
            "zeo",
            "nat",
            "lacz",
            "ura3",
            "leu2",
            "his3",
        ),
    ),
    (
        "promoter",
        (
            "promoter",
            "cmv",
            "ef1a",
            "ef-1a",
            "cag",
            "sv40",
            "t7",
            "tac",
            "lac",
            "gal1",
            "aox1",
            "p10",
            "ie1",
            "35s",
            "ubiquitin",
            "nos promoter",
        ),
    ),
    (
        "terminator",
        (
            "terminator",
            "transcription terminator",
            "t7term",
            "t7 terminator",
            "cyc1",
            "nos terminator",
        ),
    ),
    ("polyA", ("polya", "poly-a", "polyadenylation", "bgh", "sv40 poly", "nos poly")),
    (
        "MCS/assembly",
        (
            "mcs",
            "multiple cloning",
            "polylinker",
            "gateway",
            "golden gate",
            "gibson",
            "attb",
            "attp",
        ),
    ),
    (
        "RBS/Kozak",
        (
            "rbs",
            "ribosome binding",
            "ribosome-binding",
            "shine-dalgarno",
            "kozak",
            "translation initiation",
        ),
    ),
    ("linker", ("linker", "dna spacer", "assembly spacer", "inter-cassette spacer")),
    (
        "T-DNA border",
        ("t-dna border", "tdna border", "left border", "right border", "border repeat"),
    ),
    ("packaging signal", ("packaging", "psi", "cos", "wpre", "ltr")),
    ("CRISPR component", ("guide rna", "grna", "crispr", "cas9", "sgrna")),
    ("viral-specific", ("viral", "baculovirus", "lentiviral", "aav", "adenoviral", "retroviral")),
)

_HOST_KEYWORDS: tuple[tuple[str, tuple[str, ...]], ...] = (
    (
        "Bacterium",
        (
            "cole1",
            "col e1",
            "p15a",
            "pbr322",
            "puc",
            "pmb1",
            "pbb",
            "psc101",
            "r6k",
            "rk2",
            "oriv",
            "f1 ori",
            "bacterial ori",
            "pvs1",
            "agrobacterium",
            "ampr",
            "amp r",
            "bla",
            "kanr",
            "kan r",
            "nptii",
            "cat",
            "tet",
        ),
    ),
    (
        "Yeast",
        (
            "2µ",
            "2u",
            "2-micron",
            "ars",
            "cen",
            "ura3",
            "leu2",
            "his3",
            "cyc1",
            "gal1",
            "aox1",
            "yeast ori",
        ),
    ),
    (
        "Mammalian cell line",
        (
            "cmv",
            "ef1a",
            "ef-1a",
            "cag",
            "sv40",
            "sv40 ori",
            "ebv",
            "orip",
            "bpv",
            "s/mar",
            "scaffold attachment",
            "bgh",
            "wpre",
            "mammalian",
        ),
    ),
    (
        "Insect cell line",
        ("baculovirus", "baculovirus ori", "acmnpv", "p10", "ie1", "insect ori", "insect"),
    ),
    (
        "Plant",
        (
            "t-dna",
            "tdna",
            "left border",
            "right border",
            "35s",
            "nos",
            "ubiquitin",
            "plant",
            "pbin",
            "pbi",
            "pgreen",
            "pvs1",
            "psa",
            "plant ori",
        ),
    ),
    ("Phage-related system", ("phage", "f1", "lambda", "cos", "packaging")),
)


def _feature_text(feature: dict[str, Any]) -> str:
    qualifiers = feature.get("qualifiers") or {}
    qualifier_text = " ".join(
        str(value)
        for values in qualifiers.values()
        for value in (values if isinstance(values, (list, tuple)) else [values])
    )
    return " ".join(
        str(value or "") for value in (feature.get("type"), feature.get("label"), qualifier_text)
    ).casefold()


# "T7", "SV40" and the rest name an expression system, not an element: they
# appear in "T7 promoter" and in "T7 terminator" alike. On their own they are
# taken as a promoter, which is what a lone "T7" on a vector map means; beside
# a word that names another element, they are left to that element.
_SYSTEM_NAMES = frozenset(
    {"cmv", "ef1a", "ef-1a", "cag", "sv40", "t7", "tac", "lac", "gal1", "aox1",
     "p10", "ie1", "35s", "ubiquitin"}
)  # fmt: skip

_MODULE_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = tuple(
    (category, keyword_pattern(keywords)) for category, keywords in _MODULE_KEYWORDS
)
_HOST_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = tuple(
    (host, keyword_pattern(keywords)) for host, keywords in _HOST_KEYWORDS
)


def _promoter_pattern() -> re.Pattern[str]:
    return dict(_MODULE_PATTERNS)["promoter"]


def _module_categories(feature: dict[str, Any]) -> list[str]:
    existing = str(feature.get("category") or "").strip()
    text = _feature_text(feature)
    categories: list[str] = [existing] if existing in PART_CATEGORIES else []
    for category, pattern in _MODULE_PATTERNS:
        found = pattern.search(text)
        if not found or category in categories:
            continue
        if category == "promoter" and found.group().strip() in _SYSTEM_NAMES:
            continue  # decided below, once the other categories are known
        categories.append(category)
    if "promoter" not in categories and _promoter_pattern().search(text):
        named = "promoter" in text
        if named or not categories:
            categories.append("promoter")
    # ``polylinker`` is a historical MCS name, not the separate linker/spacer
    # requirement used by the guided expression workflow.
    if (
        "linker" in categories
        and "polylinker" in text
        and not any(token in text for token in ("assembly linker", "dna linker", "linker region"))
    ):
        categories.remove("linker")
    feature_type = str(feature.get("type") or "").casefold()
    if not categories and feature_type in {"cds", "gene", "orf", "coding sequence"}:
        categories.append("CDS")
    return categories


def _host_hints(text: str, category: str) -> tuple[str, ...]:
    hints = [host for host, pattern in _HOST_PATTERNS if pattern.search(text)]
    if not hints:
        if category in {
            "promoter",
            "terminator",
            "polyA",
            "RBS/Kozak",
            "linker",
            "DNA spacer",
            "MCS/assembly",
        }:
            hints = list(HOST_CATEGORIES)
        else:
            hints = ["Other supported host"]
    return tuple(dict.fromkeys(hints))


def _module_confidence(feature: dict[str, Any], categories: list[str]) -> str:
    """Classify imported evidence without turning a label into verification."""
    if str(feature.get("evidence_class") or "").strip() in {
        "Imported annotation",
        "Sequence-supported",
        "High-confidence prediction",
        "Low-confidence prediction",
        "User-defined",
    }:
        return str(feature["evidence_class"])
    if feature.get("category") in PART_CATEGORIES:
        return "User-defined"
    feature_type = str(feature.get("type") or "").casefold()
    label = str(feature.get("label") or "").strip()
    if label and feature_type in {
        "cds",
        "gene",
        "orf",
        "rep_origin",
        "promoter",
        "terminator",
        "poly_a_signal",
        "misc_feature",
    }:
        return "Imported annotation"
    return "Low-confidence prediction"


def _feature_reference_id(feature: dict[str, Any]) -> str:
    qualifiers = feature.get("qualifiers") or {}
    for key in ("db_xref", "dbxref", "accession", "gene_id", "locus_tag"):
        values = qualifiers.get(key) or []
        if not isinstance(values, (list, tuple)):
            values = [values]
        for value in values:
            if str(value).strip():
                return str(value).strip()
    return ""


def _module_warning(feature: dict[str, Any], category: str, text: str) -> str:
    """Return a module-specific caution without claiming biological verification."""
    if category == "origin" and any(token in text for token in ("orip", "ebv", "ebna")):
        return (
            "EBV oriP-like episomal maintenance requires the appropriate EBNA1/trans-acting context; "
            "this annotation does not establish that factor is present."
        )
    if category == "promoter" and any(token in text for token in ("p10", "baculovirus", "ie1")):
        return (
            "This is an insect/baculovirus expression-associated element, not evidence of an autonomous "
            "insect plasmid origin or replication system."
        )
    if category == "T-DNA border":
        return (
            "T-DNA borders define a transfer region; they are not a plant replication origin and require "
            "the appropriate Agrobacterium trans-acting delivery context."
        )
    return "Verify the module identity, provenance, compatibility and permissions before use."


def detect_plasmid_modules(document: SequenceDocument) -> list[dict[str, Any]]:
    """Detect selectable modules from annotations supplied with a plasmid.

    This is intentionally annotation- and name-based.  It does not compare the
    user sequence with a bundled vector database, and it never claims that a
    familiar label proves biological identity or host compatibility.
    """
    if not isinstance(document, SequenceDocument):
        raise TypeError("Plasmid module detection requires a SequenceDocument.")
    modules: list[dict[str, Any]] = []
    for index, feature in enumerate(document.features):
        if str(feature.get("type") or "").casefold() == "source":
            continue
        categories = _module_categories(feature)
        if not categories:
            continue
        text = _feature_text(feature)
        if any(
            token in text
            for token in (
                "unidentified",
                "not identified",
                "hypothetical",
                "no origin",
                "no marker",
            )
        ):
            continue
        try:
            start = max(0, int(feature.get("start", 0)))
            end = min(document.length, int(feature.get("end", document.length)))
        except (TypeError, ValueError):
            continue
        if end <= start:
            continue
        feature_id = str(feature.get("feature_id") or f"source-feature-{index + 1}")
        label = str(feature.get("label") or feature.get("type") or f"feature {index + 1}")
        confidence = _module_confidence(feature, categories)
        for category in categories:
            modules.append(
                {
                    "module_id": f"{document.record_id}:{feature_id}:{category}",
                    "source_record_id": document.record_id,
                    "source_name": document.name,
                    "source_filename": document.source.filename,
                    "feature_id": feature_id,
                    "label": label,
                    "type": str(feature.get("type") or "misc_feature"),
                    "category": category,
                    "start": start,
                    "end": end,
                    "ui_start": start + 1,
                    "ui_end": end,
                    "strand": feature.get("strand"),
                    "length": end - start,
                    "host_hints": list(_host_hints(text, category)),
                    "confidence": confidence,
                    "evidence": "Imported source annotation and feature-label/qualifier matching",
                    "reference_id": _feature_reference_id(feature),
                    "warning": _module_warning(feature, category, text),
                }
            )
    return modules


def normalized_plasmid_features(document: SequenceDocument) -> list[dict[str, Any]]:
    """Return source features with detected categories for validation/map output."""
    normalized: list[dict[str, Any]] = []
    for index, feature in enumerate(document.features):
        item = deepcopy(feature)
        if not item.get("feature_id"):
            item["feature_id"] = f"source-feature-{index + 1}"
        categories = _module_categories(item)
        if categories and not item.get("category"):
            item["category"] = categories[0]
        normalized.append(item)
    return normalized


def module_sequence(document: SequenceDocument, module: dict[str, Any]) -> str:
    """Extract a detected module in its annotated orientation."""
    feature = next(
        (
            item
            for item in document.features
            if str(item.get("feature_id") or "") == str(module.get("feature_id") or "")
        ),
        None,
    )
    if feature is None:
        feature_id = str(module.get("feature_id") or "")
        if feature_id.startswith("source-feature-"):
            try:
                feature = document.features[int(feature_id.rsplit("-", 1)[-1]) - 1]
            except (IndexError, TypeError, ValueError):
                feature = None
    if feature is None:
        start = int(module.get("start", 0))
        end = int(module.get("end", document.length))
        strand = module.get("strand")
        sequence = document.sequence[start:end]
        return str(Seq(sequence).reverse_complement()) if strand == -1 else sequence
    parts = feature.get("parts") or [
        {
            "start": feature.get("start", 0),
            "end": feature.get("end", 0),
            "strand": feature.get("strand"),
        }
    ]
    chunks: list[str] = []
    for part in parts:
        start = max(0, int(part.get("start", 0)))
        end = min(document.length, int(part.get("end", document.length)))
        chunk = document.sequence[start:end]
        if part.get("strand", feature.get("strand")) == -1:
            chunk = str(Seq(chunk).reverse_complement())
        chunks.append(chunk)
    return "".join(chunks)


def component_from_detected_module(
    document: SequenceDocument,
    module: dict[str, Any],
    *,
    host: str,
    name: str | None = None,
    orientation: str = "forward",
) -> DesignComponent:
    """Turn one user-annotated module into an explicitly selected component."""
    if orientation not in {"forward", "reverse"}:
        raise ValueError("Detected module orientation must be forward or reverse.")
    sequence = module_sequence(document, module)
    return DesignComponent(
        component_id=f"detected-{hashlib.sha256(str(module['module_id']).encode()).hexdigest()[:12]}",
        name=str(name or module.get("label") or module.get("category") or "detected module"),
        category=str(module["category"]),
        sequence=_normalise_dna(sequence),
        # module_sequence already follows the annotated biological orientation;
        # keeping the component forward avoids reverse-complementing it twice
        # during assembly.
        orientation=orientation,
        # Host hints come from the supplied annotation.  Keeping them here
        # lets validation reject an imported bacterial origin silently reused
        # for a yeast or mammalian propagation role.
        hosts=tuple(module.get("host_hints") or (host,)),
        source=f"user-supplied annotation: {module.get('source_name', document.name)}",
        evidence_status="annotation-derived; not independently verified",
        limitations="The label and coordinates came from a user-supplied record; CloneOne does not establish identity or host function.",
        warnings=str(module.get("warning") or "Verify the imported module before use."),
    )


def intended_component_host(
    component: DesignComponent,
    *,
    propagation_host: str,
    expression_host: str,
) -> str:
    """Resolve the host role for an imported component from its host hints.

    A shuttle design may legitimately contain one bacterial and one yeast (or
    other host) origin.  If an imported component names exactly one of the
    selected host roles, that role is preferred over the default propagation
    role.  Neutral/unknown annotations fall back to the historical role rule
    and remain explicitly subject to validation.
    """
    if component.category not in HOST_ROLE_COMPONENT_CATEGORIES:
        return expression_host
    targets = tuple(dict.fromkeys(host for host in (propagation_host, expression_host) if host))
    hinted_targets = tuple(host for host in targets if host in component.hosts)
    if len(hinted_targets) == 1:
        return hinted_targets[0]
    return propagation_host or expression_host


def component_supports_host(component: DesignComponent, host: str) -> bool:
    """Return whether an explicit component annotation supports a host role."""
    if not component.hosts or "Other supported host" in component.hosts:
        return True
    return host in component.hosts


def _feature(
    label: str,
    category: str,
    start: int,
    end: int,
    strand: int | None,
    source: str,
) -> dict[str, Any]:
    return {
        "feature_id": f"feature-{hashlib.sha1(f'{label}:{start}:{end}'.encode(), usedforsecurity=False).hexdigest()[:10]}",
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
    return tuple(dict.fromkeys(required))


# The cloning strategy a plan has unless it names another: cutting the vector
# with restriction enzymes and ligating into a polylinker.
DEFAULT_ASSEMBLY_METHOD = "Restriction / MCS"


def mcs_is_required(assembly_method: str, cargo_mode: str = "") -> bool:
    """Whether this plan has to have a multiple cloning site in it.

    One rule for both pages, so the Mac screen and the web page ask for the
    same thing. A restriction plan cuts into a polylinker, and a design whose
    cargo region *is* a cloning site plainly needs one. Gibson Assembly,
    Golden Gate and another explicit assembly make their own junctions, so
    for those an MCS is something a person may add, not something to wait for.
    """

    return str(assembly_method) == DEFAULT_ASSEMBLY_METHOD or (
        str(cargo_mode) == "Multiple cloning site"
    )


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
        issues.append(
            DesignIssue("unknown-host", f"Unknown host category: {host}", FindingSeverity.ERROR)
        )
    elif vector_type not in compatible_vector_types(host):
        issues.append(
            DesignIssue(
                "incompatible-vector-type",
                f"{vector_type} is not supported for {host} by the current validation rules.",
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
    if (
        design_context.get("cargo_mode") == "GOI coding sequence"
        and design_context.get("require_cds", True)
        and "CDS" not in categories
    ):
        essential.append("CDS")
    if (
        mcs_is_required(
            # A plan that names no method is the default one, which cuts into
            # a polylinker: saying nothing must not quietly drop the
            # requirement for a caller that never chose another method.
            str(design_context.get("assembly_method") or DEFAULT_ASSEMBLY_METHOD),
            str(design_context.get("cargo_mode") or ""),
        )
        and design_context.get("require_mcs", True)
        and "MCS/assembly" not in categories
        and "MCS/assembly" not in essential
    ):
        essential.append("MCS/assembly")
    for category in essential:
        present = category in categories or (category == "terminator" and "polyA" in categories)
        if not present:
            issues.append(
                DesignIssue(
                    "missing-essential-component",
                    f"No {category} component is annotated for this {vector_type} design.",
                    FindingSeverity.ERROR,
                )
            )
    if design_context.get("require_linker") and not any(
        category in categories for category in ("linker", "DNA spacer")
    ):
        issues.append(
            DesignIssue(
                "missing-essential-component",
                "No assembly linker or DNA spacer is annotated for this expression design; add one before proceeding.",
                FindingSeverity.ERROR,
            )
        )
    propagation_host = str(design_context.get("propagation_host") or "").strip()
    if propagation_host and propagation_host != host:
        source_origin_hints = [
            _host_hints(_feature_text(feature), "origin")
            for feature in backbone.features
            if "origin" in _module_categories(feature)
        ]
        component_origin_hints = [
            tuple(component.hosts) for component in components if component.category == "origin"
        ]
        origin_hints = [*source_origin_hints, *component_origin_hints]
        missing_hosts = [
            target
            for target in (propagation_host, host)
            if not any(
                not hints or "Other supported host" in hints or target in hints
                for hints in origin_hints
            )
        ]
    else:
        missing_hosts = []
    if missing_hosts:
        issues.append(
            DesignIssue(
                "missing-propagation-origin",
                "A design with distinct propagation and expression hosts is missing a compatible origin for: "
                + ", ".join(missing_hosts)
                + ". Add a user-supplied origin for each missing host before proceeding.",
                FindingSeverity.ERROR,
            )
        )
    if (
        design_context.get("target_selection_required")
        and not design_context.get("external_selection")
        and not design_context.get("target_selection_present")
    ):
        issues.append(
            DesignIssue(
                "missing-target-selection-marker",
                f"The selected target host ({host}) has no explicit selectable marker cassette. Add a compatible target-host marker or mark selection as external.",
                FindingSeverity.ERROR,
            )
        )
    for component in components:
        intended_host = intended_component_host(
            component,
            propagation_host=propagation_host,
            expression_host=host,
        )
        if not component_supports_host(component, intended_host):
            issues.append(
                DesignIssue(
                    "host-incompatibility",
                    f"{component.name} was declared for {', '.join(component.hosts)}, not the intended {intended_host} host.",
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
    if propagation_host:
        for feature in backbone.features:
            feature_categories = _module_categories(feature)
            for category in feature_categories:
                if category in HOST_ROLE_COMPONENT_CATEGORIES:
                    target_hosts = tuple(
                        dict.fromkeys(
                            host_value for host_value in (propagation_host, host) if host_value
                        )
                    )
                elif category in {
                    "promoter",
                    "operator/regulation",
                    "RBS/Kozak",
                    "MCS/assembly",
                    "terminator",
                    "polyA",
                    "CDS",
                }:
                    target_hosts = (host,)
                else:
                    continue
                hints = _host_hints(_feature_text(feature), category)
                if hints == ("Other supported host",) or any(
                    target in hints for target in target_hosts
                ):
                    continue
                issues.append(
                    DesignIssue(
                        "host-incompatibility",
                        f"Source feature '{feature.get('label', feature.get('type', 'feature'))}' is annotated for {', '.join(hints)}, not one of the selected host roles ({', '.join(target_hosts)}).",
                        FindingSeverity.ERROR,
                        str(feature.get("feature_id", "")),
                    )
                )
    if vector_type in {"Expression plasmid", "Viral vector"}:
        component_features = {
            str(feature.get("component_id")): feature
            for feature in features
            if feature.get("component_id")
        }
        # The expression-order rules are about the cassette this design builds.
        # A CDS that was already in the user's backbone — a repressor, a
        # resistance marker, an N-terminal tag — is part of a vector that
        # presumably works, and its own promoter may not even be annotated, so
        # it is reported for review rather than treated as unplaced cargo.
        cds_entries: list[tuple[str, str, dict[str, Any], bool]] = []
        for component in components:
            if component.category == "CDS":
                cds_feature = component_features.get(component.component_id)
                if cds_feature:
                    cds_entries.append(
                        (component.name, component.component_id, cds_feature, True)
                    )
        for feature in features:
            if feature.get("category") == "CDS" and not feature.get("component_id"):
                cds_entries.append(
                    (
                        str(feature.get("label") or "annotated CDS"),
                        str(feature.get("feature_id") or ""),
                        feature,
                        False,
                    )
                )
        for cds_name, cds_component_id, cds_feature, is_cargo in cds_entries:
            severity = FindingSeverity.ERROR if is_cargo else FindingSeverity.WARNING
            cds_start = int(cds_feature.get("start", 0))
            cds_end = int(cds_feature.get("end", 0))
            cds_strand = cds_feature.get("strand")
            upstream_promoter = any(
                feature.get("category") == "promoter"
                and int(feature.get("end", 0)) <= cds_start
                and feature.get("strand") in {None, 0, cds_strand}
                for feature in features
            )
            downstream_terminator = any(
                feature.get("category") in {"terminator", "polyA"}
                and int(feature.get("start", 0)) >= cds_end
                and feature.get("strand") in {None, 0, cds_strand}
                for feature in features
            )
            if not upstream_promoter:
                issues.append(
                    DesignIssue(
                        "expression-order-promoter",
                        (
                            f"The promoter for {cds_name} must be upstream of the CDS in the same orientation before proceeding."
                            if is_cargo
                            else f"{cds_name} came with the supplied backbone and has no promoter annotated upstream of it in the same orientation. Assembly is not blocked; verify that this backbone CDS is driven as intended."
                        ),
                        severity,
                        cds_component_id,
                    )
                )
            if is_cargo and design_context.get("require_linker"):
                upstream_linker = any(
                    feature.get("category") in {"linker", "DNA spacer"}
                    and int(feature.get("end", 0)) <= cds_start
                    and feature.get("strand") in {None, 0, cds_strand}
                    for feature in features
                )
                if not upstream_linker:
                    issues.append(
                        DesignIssue(
                            "expression-order-linker",
                            f"An assembly linker or DNA spacer for {cds_name} must be upstream of the CDS before proceeding.",
                            FindingSeverity.ERROR,
                            cds_component_id,
                        )
                    )
            if not downstream_terminator:
                issues.append(
                    DesignIssue(
                        "expression-order-terminator",
                        (
                            f"A terminator/polyadenylation feature for {cds_name} must be downstream of the CDS in the same orientation before proceeding."
                            if is_cargo
                            else f"{cds_name} came with the supplied backbone and has no terminator or polyadenylation feature annotated downstream of it in the same orientation. Assembly is not blocked; verify how its transcript ends."
                        ),
                        severity,
                        cds_component_id,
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
                    f"{enzyme} occurs {site_count} times in the complete design; an intended MCS site should be unique unless the plan explicitly accounts for every occurrence. Cut with this enzyme and every occurrence is cut, so either choose another site for the insertion or account for each one.",
                    # A caution, not a blocker: a backbone that already carries
                    # the sites a person picked for its cloning site is the
                    # ordinary case, and stopping the whole design over it left
                    # nothing to look at. The design is assembled and the
                    # enzymes that are not unique are named.
                    FindingSeverity.WARNING,
                )
            )
    if design_context.get("mcs_in_frame"):
        mcs_components = [
            component for component in components if component.category == "MCS/assembly"
        ]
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
        raise TypeError("Design and Generate Plasmid/Vector requires a SequenceDocument backbone.")
    if backbone.molecule_type is not MoleculeType.DNA or not backbone.is_valid:
        raise ValueError("The backbone must be a valid DNA sequence.")
    if not 0 <= int(insertion_position) <= backbone.length:
        raise ValueError(f"Insertion position must be between 0 and {backbone.length}.")
    if topology not in {"circular", "linear"}:
        raise ValueError("Topology must be circular or linear.")
    context = dict(design_context or {})
    component_sequences = [component.oriented_sequence() for component in components]
    cassette = "".join(component_sequences)
    position = int(insertion_position)
    assembled_sequence = backbone.sequence[:position] + cassette + backbone.sequence[position:]
    source_features = normalized_plasmid_features(backbone)
    shifted_features, issues = _shift_backbone_features(source_features, position, len(cassette))
    component_features: list[dict[str, Any]] = []
    cursor = position
    for component, sequence in zip(components, component_sequences, strict=True):
        end = cursor + len(sequence)
        component_feature = _feature(
            component.name,
            component.category,
            cursor,
            end,
            -1 if component.orientation == "reverse" else 1,
            component.source,
        )
        component_feature["component_id"] = component.component_id
        component_features.append(component_feature)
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
            parser="CloneOne Design and Generate Plasmid/Vector",
            parser_version=__version__,
            sha256=hashlib.sha256(assembled_sequence.encode("ascii")).hexdigest(),
            size_bytes=len(assembled_sequence),
            metadata={
                "backbone_record_id": backbone.record_id,
                "host": host,
                "vector_type": vector_type,
                "topology": topology,
                "design_context": context,
                "component_source_policy": "user-supplied-only",
                "storage": "session-memory-only",
            },
        ),
        description=f"CloneOne deterministic design from {backbone.name}",
        features=features,
        annotations={
            "molecule_type": "DNA",
            "topology": topology,
            "comment": (
                f"Designed in memory with CloneOne {__version__} from user-supplied sequences. "
                "Not experimentally or rights validated."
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
            "component_source_policy": "user-supplied-only",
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
            "All sequences are supplied by the user. CloneOne does not verify ownership, licensing, identity or provenance.",
            "Compatibility is a rule-based screen; host performance and construct stability require experimental verification.",
        ],
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Sequence assembly, feature coordinates, length, checksum and restriction-site counts were calculated deterministically.",
                method="Ordered string insertion using 0-based half-open coordinates",
            ),
        ],
        references=list(PLASMID_DESIGN_REFERENCES),
        export_targets=["GenBank", "FASTA", "CSV", "JSON", "SVG"],
        handoff_targets=[
            "Illustrate Plasmid/Vector/Multiple CDS",
            "Find Restriction Sites & Map",
            "Design Primers",
            "AI Review",
        ],
    )
    return PlasmidDesign(document=document, envelope=envelope, features=features, issues=issues)


def design_fasta(design: PlasmidDesign) -> str:
    return f">{design.document.name} {design.document.topology}\n{design.document.sequence}\n"


def design_json(design: PlasmidDesign) -> str:
    payload = design.envelope.to_dict()
    payload["sequence_document"] = design.document.to_dict()
    return json.dumps(payload, indent=2, sort_keys=True) + "\n"


# -- the choices and tables a design page shows ----------------------------
#
# No Streamlit and no Qt here: the web page and the Mac screen both call
# these, so the wording, the columns and the gate cannot drift.

DESIGN_MODES = ("Guided default", "Manual assembly")
DESIGN_PURPOSES = (
    "Protein expression",
    "DNA propagation",
    "Reporter expression",
    "Genome editing/delivery",
    "Custom research construct",
)
TOPOLOGY_LABELS = ("Circular plasmid", "Linear DNA construct")
ASSEMBLY_METHODS = (
    DEFAULT_ASSEMBLY_METHOD,
    "Gibson Assembly",
    "Golden Gate",
    "Other explicit assembly",
)
PROMOTER_SYSTEMS = ("Host-compatible constitutive", "T7", "Other inducible", "User-defined")
CARGO_MODES = ("GOI coding sequence", "Multiple cloning site")
ORIENTATION_LABELS = ("Annotated orientation", "Reverse-complement")


def preferred_vector_type(purpose: str, vector_options: Sequence[str]) -> str:
    """The vector type a purpose opens on, as the design page preselects it."""

    if (
        purpose in {"Protein expression", "Reporter expression"}
        and "Expression plasmid" in vector_options
    ):
        return "Expression plasmid"
    return vector_options[0]


def source_manifest_rows(
    documents: Sequence[SequenceDocument], names: Mapping[str, str] | None = None
) -> list[dict[str, Any]]:
    """One row per supplied record: what was read, not what it means."""

    names = dict(names or {})
    return [
        {
            "Source name": names.get(document.record_id, document.name),
            "Source file": document.source.filename or "pasted/in-memory",
            "Length (bp)": document.length,
            "Topology": document.topology,
            "Imported annotations": len(document.features),
            "Provenance": document.source.method,
        }
        for document in documents
    ]


def source_manifest(
    documents: Sequence[SequenceDocument], names: Mapping[str, str] | None = None
) -> list[dict[str, Any]]:
    """The audit record of the supplied files, carried into the design context."""

    names = dict(names or {})
    return [
        {
            "record_id": document.record_id,
            "name": names.get(document.record_id, document.name),
            "filename": document.source.filename,
            "length": document.length,
            "topology": document.topology,
            "annotation_count": len(document.features),
            "provenance": document.source.method,
        }
        for document in documents
    ]


def module_strand_label(module: Mapping[str, Any]) -> str:
    strand = module.get("strand")
    if strand == 1:
        return "+"
    if strand == -1:
        return "−"
    return "unspecified"


def module_choice_label(module: Mapping[str, Any]) -> str:
    """How a detected module is named in the chooser."""

    return (
        f"{module['source_name']} · {module['category']} · {module['label']} · "
        f"{module['ui_start']}–{module['ui_end']} · {module['confidence']}"
    )


def detected_module_rows(modules: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """The detected-module table, with its evidence and its cautions."""

    return [
        {
            "Source": module["source_name"],
            "Module": module["label"],
            "Category": module["category"],
            "Coordinates (1-based)": f"{module['ui_start']}–{module['ui_end']}",
            "Source file": module["source_filename"] or "pasted/in-memory",
            "Strand": module_strand_label(module),
            "Evidence": module["evidence"],
            "Confidence": module["confidence"],
            "Host hints": ", ".join(module["host_hints"]),
            "Reference ID": module.get("reference_id", ""),
            "Module caution": module.get("warning", ""),
        }
        for module in modules
    ]


def design_issue_rows(design: PlasmidDesign) -> list[dict[str, Any]]:
    """The deterministic validation findings as display rows."""

    return [
        {
            "Severity": issue.severity.value,
            "Code": issue.code,
            "Finding": issue.message,
            "Component": issue.component_id,
        }
        for issue in design.issues
    ]


def design_metrics(design: PlasmidDesign) -> list[tuple[str, str]]:
    """The four numbers shown above a finished design."""

    results = design.envelope.results
    return [
        ("Backbone", f"{int(results['backbone_length']):,} bp"),
        ("Inserted", f"{int(results['inserted_length']):,} bp"),
        ("Total", f"{design.document.length:,} bp"),
        ("Status", str(results["status"])),
    ]


def module_host_role(
    module: Mapping[str, Any], *, propagation_host: str, expression_host: str
) -> str:
    """Which host an imported module is meant for: propagation or final."""

    if module["category"] in HOST_ROLE_COMPONENT_CATEGORIES:
        return propagation_host
    return expression_host


def missing_design_requirements(
    backbone: SequenceDocument,
    components: Sequence[DesignComponent],
    *,
    vector_type: str,
    propagation_host: str,
    expression_host: str,
    assembly_method: str = DEFAULT_ASSEMBLY_METHOD,
    cargo_mode: str = "",
) -> list[str]:
    """The mandatory modules an assembly is still missing.

    This is the gate a design page applies before it offers to assemble, so
    the person is told what is missing instead of meeting a failed run. The
    cloning method is part of the question: only a plan that cuts into a
    polylinker has to have one.
    """

    categories = [str(feature.get("category") or "") for feature in backbone.features] + [
        str(component.category) for component in components
    ]
    missing: list[str] = []
    if vector_type == "Expression plasmid":
        wanted = [
            ("origin", "origin"),
            ("marker", "selection marker"),
            ("promoter", "promoter"),
            ("terminator", "terminator/polyA"),
        ]
        if mcs_is_required(assembly_method, cargo_mode):
            wanted.insert(3, ("MCS/assembly", "MCS/acceptor region"))
        for category, label in wanted:
            present = category in categories or (category == "terminator" and "polyA" in categories)
            if not present:
                missing.append(label)
        if not any(category in categories for category in ("linker", "DNA spacer")):
            missing.append("assembly linker/DNA spacer")
    if propagation_host != expression_host and categories.count("origin") < 2:
        missing.append("a compatible origin for each selected host")
    return missing
