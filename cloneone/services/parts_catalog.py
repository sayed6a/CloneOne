"""Curated, versioned biological-parts catalog for the public Stage 7 release.

The repository is rebuilt in memory for each query.  It contains application
reference data only and does not persist user inputs, searches, or designs.
"""

from __future__ import annotations

import json
import sqlite3
from dataclasses import asdict, dataclass
from typing import Any

from Bio.Seq import Seq

from cloneone.services.reference_vectors import REFERENCE_VECTORS, reference_vector

CATALOG_RELEASE = "2026.08.29-r2"
CATALOG_SCHEMA_VERSION = "1"
CATALOG_REVIEW_STATUS = "pending independent curator approval"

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
    "vector",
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
    "CRISPR component",
    "regulatory RNA",
    "copy-number control",
    "packaging signal",
    "viral-specific",
    "user-defined",
)

REDISTRIBUTABLE = "redistributable"
REFERENCE_ONLY = "reference-only"


@dataclass(frozen=True)
class PartRecord:
    part_id: str
    name: str
    category: str
    function: str
    hosts: tuple[str, ...]
    vector_types: tuple[str, ...]
    orientation: str
    sequence: str
    source_title: str
    source_accession: str
    source_url: str
    source_coordinates: str
    evidence_status: str
    redistribution_status: str
    licence_note: str
    limitations: str
    warnings: str
    version: str = "1"

    @property
    def sequence_available(self) -> bool:
        return bool(self.sequence) and self.redistribution_status == REDISTRIBUTABLE

    def to_dict(self, *, include_sequence: bool = True) -> dict[str, Any]:
        data = asdict(self)
        data["hosts"] = list(self.hosts)
        data["vector_types"] = list(self.vector_types)
        data["sequence_available"] = self.sequence_available
        data["sequence_length"] = len(self.sequence)
        if not include_sequence:
            data.pop("sequence")
        return data


def _slice(accession: str, start: int, end: int, strand: int = 1) -> str:
    sequence = reference_vector(accession).sequence()[start:end]
    return str(Seq(sequence).reverse_complement()) if strand == -1 else sequence


_NCBI_POLICY = (
    "NCBI molecular database sequence data may be used and distributed under the NCBI data "
    "usage policy; independently copyrighted third-party material is not implied to be licensed."
)


def _records() -> tuple[PartRecord, ...]:
    vector_rows = tuple(
        PartRecord(
            part_id=f"vector-{vector.accession.lower().replace('.', '-')}",
            name=f"{vector.name} complete reference vector",
            category="vector",
            function=vector.description,
            hosts=(vector.host,),
            vector_types=(vector.vector_type, "Cloning vector"),
            orientation="as deposited",
            sequence=vector.sequence(),
            source_title=f"NCBI Nucleotide {vector.accession}",
            source_accession=vector.accession,
            source_url=vector.source_url,
            source_coordinates=f"1..{vector.length}",
            evidence_status="verified reference sequence",
            redistribution_status=REDISTRIBUTABLE,
            licence_note=_NCBI_POLICY,
            limitations="Reference sequence only; laboratory stock identity and mutations must be verified.",
            warnings="Do not assume an available physical plasmid matches this reference record.",
        )
        for vector in REFERENCE_VECTORS.values()
    )
    pbr = (
        PartRecord(
            "pbr322-tet-cds",
            "pBR322 tetracycline-resistance CDS",
            "marker",
            "Bacterial tetracycline-resistance selectable marker annotated as tet.",
            ("Bacterium",),
            ("Plasmid", "Cloning vector", "Expression plasmid"),
            "forward",
            _slice("J01749.1", 85, 1276),
            "NCBI pBR322 feature annotation",
            "J01749.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/J01749.1",
            "86..1276",
            "database annotation",
            REDISTRIBUTABLE,
            _NCBI_POLICY,
            "Resistance phenotype depends on host, expression context, selection conditions and intact sequence.",
            "Antimicrobial-resistance sequences require appropriate institutional biosafety practice.",
        ),
        PartRecord(
            "pbr322-bla-cds",
            "pBR322 beta-lactamase CDS",
            "marker",
            "Bacterial beta-lactam resistance selectable marker annotated as bla.",
            ("Bacterium",),
            ("Plasmid", "Cloning vector", "Expression plasmid"),
            "reverse in source; sequence normalized 5′→3′",
            _slice("J01749.1", 3292, 4153, -1),
            "NCBI pBR322 feature annotation",
            "J01749.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/J01749.1",
            "complement(3293..4153)",
            "database annotation",
            REDISTRIBUTABLE,
            _NCBI_POLICY,
            "Resistance phenotype depends on host, expression context, selection conditions and intact sequence.",
            "Antimicrobial-resistance sequences require appropriate institutional biosafety practice.",
        ),
        PartRecord(
            "pbr322-rop-cds",
            "pBR322 ROP protein CDS",
            "copy-number control",
            "Encodes the ROP copy-number control protein annotated in pBR322.",
            ("Bacterium",),
            ("Plasmid", "Cloning vector"),
            "forward",
            _slice("J01749.1", 1914, 2106),
            "NCBI pBR322 feature annotation",
            "J01749.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/J01749.1",
            "1915..2106",
            "database annotation",
            REDISTRIBUTABLE,
            _NCBI_POLICY,
            "Copy-number behavior is context- and host-dependent.",
            "This CDS alone does not constitute a complete replication origin.",
        ),
        PartRecord(
            "pbr322-p2-promoter",
            "pBR322 promoter P2 annotated motif",
            "promoter",
            "Short promoter-related feature annotated as promoter P2 in J01749.1.",
            ("Bacterium",),
            ("Plasmid", "Cloning vector", "Expression plasmid"),
            "forward",
            _slice("J01749.1", 42, 49),
            "NCBI pBR322 feature annotation",
            "J01749.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/J01749.1",
            "43..49",
            "database annotation",
            REDISTRIBUTABLE,
            _NCBI_POLICY,
            "This deposited seven-base feature is not a complete independently validated promoter module.",
            "Use only as an annotation example; verify the full regulatory context experimentally.",
        ),
    )
    reference_only = (
        PartRecord(
            "prs316-cen6-ars4",
            "pRS316 CEN6/ARS4 maintenance module",
            "origin",
            "Centromeric/ARS maintenance module used in a yeast shuttle vector.",
            ("Yeast",),
            ("Shuttle vector", "Plasmid"),
            "verify from source record",
            "",
            "NCBI pRS316 complete sequence",
            "U03442.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/U03442.1",
            "not bundled",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Exact boundaries require a curator-reviewed feature source before reuse.",
            "Reference-only: CloneOne will not copy this sequence into a design.",
        ),
        PartRecord(
            "prs316-ura3",
            "pRS316 URA3 selectable marker",
            "marker",
            "Yeast auxotrophic selection marker represented in the pRS316 reference vector.",
            ("Yeast",),
            ("Shuttle vector", "Plasmid"),
            "verify from source record",
            "",
            "NCBI pRS316 complete sequence",
            "U03442.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/U03442.1",
            "not bundled",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Marker performance and boundaries must be verified for the intended yeast strain.",
            "Reference-only: CloneOne will not copy this sequence into a design.",
        ),
        PartRecord(
            "rsv5-sv40-promoter",
            "SV40 early promoter/origin region in RSV.5(neo)",
            "promoter",
            "Mammalian expression regulatory region annotated in the source vector.",
            ("Mammalian cell line",),
            ("Expression plasmid", "Viral vector"),
            "forward in source",
            "",
            "NCBI RSV.5(neo) complete sequence",
            "M83237.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/M83237.1",
            "2198..2542",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Promoter performance is cell-line and context dependent.",
            "Reference-only: retrieve and verify the current source record before use.",
        ),
        PartRecord(
            "rsv5-neo-marker",
            "RSV.5(neo) neomycin-resistance region",
            "marker",
            "Neomycin/G418 selection region annotated in a mammalian expression vector.",
            ("Mammalian cell line",),
            ("Expression plasmid",),
            "forward in source",
            "",
            "NCBI RSV.5(neo) complete sequence",
            "M83237.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/M83237.1",
            "880..2197",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Selection phenotype depends on cell line, expression and experimental conditions.",
            "Reference-only: retrieve and verify the current source record before use.",
        ),
        PartRecord(
            "ptie1-hr5",
            "Baculovirus hr5 enhancer/origin region in pTIE1",
            "operator/regulation",
            "Baculovirus hr5 enhancer/origin-of-replication region annotated in pTIE1.",
            ("Insect cell line",),
            ("Expression plasmid", "Viral vector"),
            "forward in source",
            "",
            "NCBI pTIE1 complete sequence",
            "AY522575.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/AY522575.1",
            "290..801",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Function depends on baculovirus and insect-cell context.",
            "Reference-only: not a complete viral system or safety assessment.",
        ),
        PartRecord(
            "ptie1-ie1-promoter",
            "Baculovirus IE1 promoter in pTIE1",
            "promoter",
            "Immediate-early promoter annotated for insect-cell expression.",
            ("Insect cell line",),
            ("Expression plasmid", "Viral vector"),
            "forward in source",
            "",
            "NCBI pTIE1 complete sequence",
            "AY522575.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/AY522575.1",
            "832..1429",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Promoter activity depends on the complete regulatory and cellular context.",
            "Reference-only: retrieve and verify the current source record before use.",
        ),
        PartRecord(
            "pyl1300-p35s",
            "CaMV 35S promoter region in pYL1300UaUf",
            "promoter",
            "Plant expression promoter region annotated in the source vector.",
            ("Plant",),
            ("Expression plasmid", "Shuttle vector"),
            "reverse in source",
            "",
            "NCBI pYL1300UaUf complete sequence",
            "OL962695.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/OL962695.1",
            "complement(8685..9464)",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Promoter activity is species, tissue and context dependent.",
            "Reference-only: retrieve and verify the current source record before use.",
        ),
        PartRecord(
            "pyl1300-hpt",
            "Hygromycin phosphotransferase marker in pYL1300UaUf",
            "marker",
            "Plant-compatible hygromycin selection CDS annotated in the source vector.",
            ("Plant",),
            ("Expression plasmid", "Shuttle vector"),
            "reverse in source",
            "",
            "NCBI pYL1300UaUf complete sequence",
            "OL962695.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/OL962695.1",
            "complement(7625..8650)",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Selection performance depends on species, tissue and experimental conditions.",
            "Reference-only: retrieve and verify the current source record before use.",
        ),
        PartRecord(
            "m13-packaging-reference",
            "M13 packaging-signal reference",
            "packaging signal",
            "Filamentous-phage packaging element represented by the M13mp18 reference record.",
            ("Phage-related system", "Bacterium"),
            ("Phagemid", "Viral vector"),
            "verify from source record",
            "",
            "NCBI M13mp18 reference record",
            "X02513.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/X02513.1",
            "not bundled",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Exact sequence boundaries and helper-phage requirements must be verified.",
            "Reference-only: this is not a complete packaging or biosafety specification.",
        ),
        PartRecord(
            "m13-origin-reference",
            "M13 intergenic origin reference",
            "origin",
            "Filamentous-phage origin region represented by the M13mp18 reference record.",
            ("Phage-related system", "Bacterium"),
            ("Phagemid", "Viral vector"),
            "verify from source record",
            "",
            "NCBI M13mp18 reference record",
            "X02513.1",
            "https://www.ncbi.nlm.nih.gov/nuccore/X02513.1",
            "not bundled",
            "curated citation; sequence not redistributed",
            REFERENCE_ONLY,
            _NCBI_POLICY,
            "Function depends on host and helper system.",
            "Reference-only: retrieve and verify the current source record before use.",
        ),
    )
    functional_references = (
        PartRecord(
            "his6-tag-reference",
            "Polyhistidine affinity-tag reference",
            "purification tag",
            "Short histidine-rich peptide tags support immobilized-metal affinity purification; coding sequence depends on codon choice and fusion design.",
            HOST_CATEGORIES,
            ("Expression plasmid", "Plasmid", "Shuttle vector"),
            "protein-fusion dependent",
            "",
            "Hochuli et al., Biotechnology 1988",
            "doi:10.1038/nbt1188-1321",
            "https://doi.org/10.1038/nbt1188-1321",
            "sequence not bundled",
            "peer-reviewed method reference; sequence variant not selected",
            REFERENCE_ONLY,
            "Consult the source and intended expression system before choosing a coding sequence.",
            "Histidine-tag position and accessibility can alter purification and protein behavior.",
            "Reference-only: peptide identity must be evaluated after translation, not as one universal DNA motif.",
        ),
        PartRecord(
            "sumo-fusion-reference",
            "SUMO solubility-fusion reference",
            "solubility fusion",
            "SUMO fusion systems can improve soluble expression and provide a protease-cleavable fusion context.",
            ("Bacterium", "Yeast", "Other eukaryotic expression host"),
            ("Expression plasmid",),
            "in-frame protein fusion",
            "",
            "Malakhov et al., Journal of Structural and Functional Genomics 2004",
            "doi:10.1023/B:JSFG.0000029238.70316.F1",
            "https://doi.org/10.1023/B:JSFG.0000029238.70316.F1",
            "sequence not bundled",
            "peer-reviewed method reference",
            REFERENCE_ONLY,
            "Select a defined SUMO system and verify its licence, host, protease and junction requirements.",
            "Solubility improvement is protein- and context-dependent.",
            "Reference-only: CloneOne does not infer a SUMO coding sequence.",
        ),
        PartRecord(
            "flexible-linker-reference",
            "Flexible protein-linker reference",
            "protein linker",
            "Flexible peptide linkers can separate fused protein domains; composition and length are design variables.",
            HOST_CATEGORIES,
            ("Expression plasmid",),
            "in-frame protein fusion",
            "",
            "Chen, Zaro and Shen, Advanced Drug Delivery Reviews 2013",
            "doi:10.1016/j.addr.2012.09.039",
            "https://doi.org/10.1016/j.addr.2012.09.039",
            "sequence not bundled",
            "peer-reviewed review reference",
            REFERENCE_ONLY,
            "Linker choice depends on domain geometry, function, proteolysis and expression context.",
            "A protein linker is not interchangeable with a DNA assembly overlap or non-coding spacer.",
            "Reference-only: no universal linker sequence is selected.",
        ),
        PartRecord(
            "gfp-reference",
            "Aequorea victoria GFP reference",
            "reporter",
            "Fluorescent reporter reference for protein-level annotation and expression-cassette planning.",
            HOST_CATEGORIES,
            ("Expression plasmid", "Shuttle vector"),
            "in-frame CDS",
            "",
            "UniProt GFP_AEQVI",
            "P42212",
            "https://www.uniprot.org/uniprotkb/P42212/entry",
            "sequence not bundled",
            "curated protein reference",
            REFERENCE_ONLY,
            "Reporter variants differ in sequence, maturation, excitation/emission and host performance.",
            "Choose and cite a specific variant before design or annotation.",
            "Reference-only: CloneOne does not substitute a GFP variant automatically.",
        ),
        PartRecord(
            "sv40-nls-reference",
            "SV40 large-T nuclear-localization signal reference",
            "localization signal",
            "Classical nuclear-localization signal reference used in protein-fusion design.",
            ("Mammalian cell line", "Other eukaryotic expression host"),
            ("Expression plasmid", "Viral vector"),
            "in-frame protein fusion",
            "",
            "Kalderon et al., Cell 1984",
            "doi:10.1016/0092-8674(84)90457-4",
            "https://doi.org/10.1016/0092-8674(84)90457-4",
            "sequence not bundled",
            "peer-reviewed functional evidence",
            REFERENCE_ONLY,
            "Localization depends on cargo, copy number, accessibility and cell context.",
            "Protein-level identity and fusion orientation must be verified.",
            "Reference-only: no DNA sequence is inferred.",
        ),
        PartRecord(
            "loxp-reference",
            "Cre–loxP recombination-site reference",
            "recombination site",
            "Site-specific recombination element for Cre-dependent DNA rearrangement strategies.",
            HOST_CATEGORIES,
            ("Plasmid", "Expression plasmid", "Shuttle vector", "Viral vector"),
            "directional site",
            "",
            "Hoess and Abremski, PNAS 1984",
            "doi:10.1073/pnas.81.4.1026",
            "https://doi.org/10.1073/pnas.81.4.1026",
            "sequence not bundled",
            "peer-reviewed mechanistic reference",
            REFERENCE_ONLY,
            "Recombination outcome depends on site orientation, variant identity and cellular context.",
            "Confirm exact site sequence and all unintended sites before use.",
            "Reference-only: CloneOne does not infer a loxP sequence.",
        ),
        PartRecord(
            "spcas9-reference",
            "Streptococcus pyogenes Cas9 reference",
            "CRISPR component",
            "Reference nuclease for SpCas9-based DNA-targeting systems.",
            HOST_CATEGORIES,
            ("Expression plasmid", "Viral vector", "Shuttle vector"),
            "CDS and system dependent",
            "",
            "UniProt CAS9_STRP1",
            "Q99ZW2",
            "https://www.uniprot.org/uniprotkb/Q99ZW2/entry",
            "sequence not bundled",
            "curated protein reference",
            REFERENCE_ONLY,
            "A complete system also requires a compatible guide architecture, PAM rule, delivery context and validation plan.",
            "Do not infer activity, specificity or safety from component identity alone.",
            "Reference-only: CloneOne does not insert a Cas9 coding sequence automatically.",
        ),
    )
    return vector_rows + pbr + reference_only + functional_references


def _connection() -> sqlite3.Connection:
    connection = sqlite3.connect(":memory:")
    connection.row_factory = sqlite3.Row
    connection.executescript(
        """
        CREATE TABLE catalog_release (
            release_id TEXT PRIMARY KEY,
            schema_version TEXT NOT NULL,
            review_status TEXT NOT NULL
        );
        CREATE TABLE part (
            part_id TEXT PRIMARY KEY,
            name TEXT NOT NULL,
            category TEXT NOT NULL,
            function TEXT NOT NULL,
            hosts_json TEXT NOT NULL,
            vector_types_json TEXT NOT NULL,
            orientation TEXT NOT NULL,
            sequence TEXT NOT NULL,
            source_title TEXT NOT NULL,
            source_accession TEXT NOT NULL,
            source_url TEXT NOT NULL,
            source_coordinates TEXT NOT NULL,
            evidence_status TEXT NOT NULL,
            redistribution_status TEXT NOT NULL,
            licence_note TEXT NOT NULL,
            limitations TEXT NOT NULL,
            warnings TEXT NOT NULL,
            version TEXT NOT NULL,
            release_id TEXT NOT NULL REFERENCES catalog_release(release_id)
        );
        CREATE INDEX part_category_idx ON part(category);
        CREATE INDEX part_source_idx ON part(source_accession);
        """
    )
    connection.execute(
        "INSERT INTO catalog_release VALUES (?, ?, ?)",
        (CATALOG_RELEASE, CATALOG_SCHEMA_VERSION, CATALOG_REVIEW_STATUS),
    )
    for record in _records():
        connection.execute(
            "INSERT INTO part VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (
                record.part_id,
                record.name,
                record.category,
                record.function,
                json.dumps(record.hosts),
                json.dumps(record.vector_types),
                record.orientation,
                record.sequence,
                record.source_title,
                record.source_accession,
                record.source_url,
                record.source_coordinates,
                record.evidence_status,
                record.redistribution_status,
                record.licence_note,
                record.limitations,
                record.warnings,
                record.version,
                CATALOG_RELEASE,
            ),
        )
    connection.commit()
    return connection


def _row_to_record(row: sqlite3.Row) -> PartRecord:
    return PartRecord(
        part_id=row["part_id"],
        name=row["name"],
        category=row["category"],
        function=row["function"],
        hosts=tuple(json.loads(row["hosts_json"])),
        vector_types=tuple(json.loads(row["vector_types_json"])),
        orientation=row["orientation"],
        sequence=row["sequence"],
        source_title=row["source_title"],
        source_accession=row["source_accession"],
        source_url=row["source_url"],
        source_coordinates=row["source_coordinates"],
        evidence_status=row["evidence_status"],
        redistribution_status=row["redistribution_status"],
        licence_note=row["licence_note"],
        limitations=row["limitations"],
        warnings=row["warnings"],
        version=row["version"],
    )


def search_parts(
    query: str = "",
    *,
    host: str | None = None,
    category: str | None = None,
    sequence_status: str | None = None,
    sort_by: str = "name",
) -> list[PartRecord]:
    """Search the immutable catalog using explicit compatibility filters."""
    if host and host not in HOST_CATEGORIES:
        raise ValueError(f"Unknown host category: {host}")
    if category and category not in PART_CATEGORIES:
        raise ValueError(f"Unknown part category: {category}")
    if sequence_status and sequence_status not in {REDISTRIBUTABLE, REFERENCE_ONLY}:
        raise ValueError(f"Unknown sequence status: {sequence_status}")
    sort_columns = {
        "name": "name COLLATE NOCASE",
        "category": "category COLLATE NOCASE, name COLLATE NOCASE",
        "source": "source_accession COLLATE NOCASE, name COLLATE NOCASE",
    }
    if sort_by not in sort_columns:
        raise ValueError(f"Unknown catalog sort: {sort_by}")
    clauses: list[str] = []
    values: list[str] = []
    text = str(query or "").strip().lower()
    if text:
        clauses.append(
            "lower(name || ' ' || function || ' ' || source_accession || ' ' || category) LIKE ?"
        )
        values.append(f"%{text}%")
    if host:
        clauses.append("hosts_json LIKE ?")
        values.append(f'%"{host}"%')
    if category:
        clauses.append("category = ?")
        values.append(category)
    if sequence_status:
        clauses.append("redistribution_status = ?")
        values.append(sequence_status)
    where = " WHERE " + " AND ".join(clauses) if clauses else ""
    connection = _connection()
    try:
        rows = connection.execute(
            f"SELECT * FROM part{where} ORDER BY {sort_columns[sort_by]}",
            values,
        ).fetchall()
        return [_row_to_record(row) for row in rows]
    finally:
        connection.close()


def get_part(part_id: str) -> PartRecord:
    connection = _connection()
    try:
        row = connection.execute("SELECT * FROM part WHERE part_id = ?", (str(part_id),)).fetchone()
        if row is None:
            raise KeyError(f"Unknown biological part: {part_id}")
        return _row_to_record(row)
    finally:
        connection.close()


def catalog_manifest() -> dict[str, Any]:
    records = search_parts()
    return {
        "release": CATALOG_RELEASE,
        "schema_version": CATALOG_SCHEMA_VERSION,
        "review_status": CATALOG_REVIEW_STATUS,
        "record_count": len(records),
        "sequence_records": sum(record.sequence_available for record in records),
        "reference_only_records": sum(not record.sequence_available for record in records),
        "hosts": list(HOST_CATEGORIES),
        "categories": list(PART_CATEGORIES),
    }
