"""Structural homologs from Foldseek, and what they are evidence of.

A Foldseek search answers one question: what known structures look like this
one. For someone about to express a protein, the answer carries something no
sequence-composition model can carry -- **a hit in the Protein Data Bank is a
protein that somebody expressed, purified and got to diffract or resolve.**
Its construct boundaries were published. That is empirical evidence about what
is expressible, not a prediction, and it is the most defensible thing in this
whole area.

It is also evidence about a relative, never about your construct. A close
structural homolog that crystallised does not mean yours will. The wording of
every statement here is chosen to keep that line visible.

Two kinds of query, and the difference matters
----------------------------------------------
*From a structure.* Given a model file -- an AlphaFold DB entry, or any PDB or
mmCIF file -- Foldseek reads real alpha-carbon coordinates. Structural
similarity measures that need those coordinates, TM-score and LDDT, are
available, and they are the numbers worth reading.

*From a sequence, via ProstT5.* Foldseek can translate a plain amino-acid
sequence into its structural alphabet directly, with no structure predicted
and no coordinates produced. This is the path for a construct that has no
model anywhere: an engineered sequence, a chimera, an insert with a tag and a
linker on it. The cost is stated by Foldseek itself, and enforced below:
**with a ProstT5 query there are no alpha carbons, so TM-score and LDDT cannot
be reported.** Asking for them is refused here rather than silently dropped,
because a missing column in a table of similarity measures is exactly the kind
of absence a reader fills in with an assumption.

Nothing in this module computes a structure, an alignment or a score. Foldseek
does all of it; CloneOne assembles the command, reads the table back, and
refuses to describe the result as more than it is.

Sources
-------
- van Kempen M, Kim SS, Tumescheit C, et al. Fast and accurate protein
  structure search with Foldseek. Nat Biotechnol 2024;42(2):243-246.
- ProstT5, the sequence-to-structural-alphabet translation Foldseek uses for
  FASTA queries: NAR Genomics and Bioinformatics 2024;6(4):lqae150.
"""

from __future__ import annotations

import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.foldseek_runtime import (
    PROSTT5_MISSING,
    foldseek_version,
    require_foldseek,
)
from cloneone.services.method_sources import MethodProvenance

#: Foldseek's own default columns, as its documentation states them.
DEFAULT_FIELDS: tuple[str, ...] = (
    "query",
    "target",
    "fident",
    "alnlen",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "tstart",
    "tend",
    "evalue",
    "bits",
)

#: What CloneOne asks for when the query has coordinates: the default columns
#: worth keeping, plus the structural measures that need alpha carbons.
STRUCTURE_FIELDS: tuple[str, ...] = (
    "query",
    "target",
    "fident",
    "alnlen",
    "qstart",
    "qend",
    "tstart",
    "tend",
    "evalue",
    "bits",
    "prob",
    "alntmscore",
    "lddt",
)

#: What CloneOne asks for from a ProstT5 query: the same, without the two
#: measures Foldseek cannot produce without alpha carbons.
SEQUENCE_FIELDS: tuple[str, ...] = (
    "query",
    "target",
    "fident",
    "alnlen",
    "qstart",
    "qend",
    "tstart",
    "tend",
    "evalue",
    "bits",
    "prob",
)

#: Fields Foldseek documents as unavailable for a database built from a FASTA
#: through ProstT5, because each needs alpha-carbon coordinates.
CA_DEPENDENT_FIELDS: frozenset[str] = frozenset(
    {"alntmscore", "qtmscore", "ttmscore", "lddt", "lddtfull", "qca", "tca", "u", "t"}
)

#: Columns parsed as numbers. Everything else is kept as the text Foldseek gave.
NUMERIC_FIELDS: frozenset[str] = frozenset(
    {
        "fident",
        "evalue",
        "bits",
        "prob",
        "alntmscore",
        "qtmscore",
        "ttmscore",
        "lddt",
    }
)
INTEGER_FIELDS: frozenset[str] = frozenset(
    {"alnlen", "mismatch", "gapopen", "qstart", "qend", "tstart", "tend"}
)

#: The databases Foldseek can fetch, as named in its own documentation. Listed
#: so a screen can offer them without inventing a name that will not download.
TARGET_DATABASES: tuple[tuple[str, str], ...] = (
    ("PDB", "The Protein Data Bank: experimentally determined structures."),
    ("Alphafold/Swiss-Prot", "AlphaFold models of the reviewed part of UniProt."),
    ("Alphafold/Proteome", "AlphaFold models of the reference proteomes."),
    ("Alphafold/UniProt", "AlphaFold models of UniProt. The largest, by a long way."),
    ("Alphafold/UniProt50", "AlphaFold models clustered at 50% identity."),
    ("ESMAtlas30", "ESM Atlas models clustered at 30% identity. No taxonomy."),
)

#: An AlphaFold DB model's file name, as Foldseek reports it in the target
#: column: AF-<accession>-F<fragment>-model_v<version>.
AFDB_TARGET = re.compile(r"^AF-([A-Z0-9]+)-F(\d+)-model_v(\d+)", re.IGNORECASE)
#: A PDB entry and chain, as the PDB database reports it: 1abc_A.
PDB_TARGET = re.compile(r"^([0-9][A-Za-z0-9]{3})_([A-Za-z0-9]+)")

CITATIONS = (
    "van Kempen M, Kim SS, Tumescheit C, et al. Nat Biotechnol 2024;42(2):243-246.",
    "ProstT5. NAR Genomics and Bioinformatics 2024;6(4):lqae150.",
)
LIMITATIONS = (
    (
        "Every number in a hit is Foldseek's. CloneOne assembles the command and reads the "
        "table; it computes no alignment and no score."
    ),
    (
        "A hit is evidence about another protein. That a structural relative was expressed, "
        "purified and solved says the fold can be handled, not that your construct will "
        "express, fold or stay soluble."
    ),
    (
        "From a ProstT5 query there are no alpha carbons, so Foldseek reports no TM-score "
        "and no LDDT. Those columns are absent rather than zero, and CloneOne refuses to "
        "ask for them in that mode."
    ),
    (
        "The result depends entirely on which database was downloaded and when. A database "
        "is Foldseek's to fetch and the person's to keep current; CloneOne records which "
        "one was searched and cannot tell how old it is."
    ),
    (
        "ProstT5 translates a sequence into a structural alphabet. It predicts no "
        "coordinates, so nothing in that mode is a predicted structure of your sequence."
    ),
)


def resolve_fields(fields=None, *, prostt5: bool) -> tuple[str, ...]:
    """The output columns to ask Foldseek for, refusing ones it cannot fill.

    With ``prostt5`` true the query has no alpha carbons. Any field that needs
    them is refused with the reason, rather than requested and reported empty.
    """

    # None means "choose for me"; an empty collection means the caller asked
    # for no columns at all, which is a mistake rather than a default.
    if fields is None:
        chosen: tuple[str, ...] = SEQUENCE_FIELDS if prostt5 else STRUCTURE_FIELDS
    else:
        chosen = tuple(fields)
    if not chosen:
        raise ValueError("A search has to report at least one column.")
    if prostt5:
        refused = sorted(set(chosen) & CA_DEPENDENT_FIELDS)
        if refused:
            raise ValueError(
                "Foldseek cannot report " + ", ".join(refused) + " for a query translated "
                "from sequence by ProstT5: those measures need alpha-carbon coordinates, "
                "and a sequence query has none. Search from a structure file to get them, "
                "or drop them from the requested columns."
            )
    return chosen


def easy_search_command(
    query: str | Path,
    target_db: str | Path,
    output: str | Path,
    tmp_dir: str | Path,
    *,
    prostt5_model: str | Path | None = None,
    fields=None,
    executable: str = "foldseek",
) -> list[str]:
    """The Foldseek command line for one search, as a list of arguments.

    Built here rather than inline so that a test can read the command without
    running it, and so that the one place a flag is spelled is the one place it
    has to be corrected. ``prostt5_model`` points at the weights directory and
    turns this into a search from a plain amino-acid FASTA.
    """

    chosen = resolve_fields(fields, prostt5=prostt5_model is not None)
    command = [
        str(executable),
        "easy-search",
        str(query),
        str(target_db),
        str(output),
        str(tmp_dir),
        "--format-output",
        ",".join(chosen),
    ]
    if prostt5_model is not None:
        command += ["--prostt5-model", str(prostt5_model)]
    return command


@dataclass(frozen=True)
class HomologyHit:
    """One row of Foldseek's output table, typed and named.

    ``values`` holds every column that was asked for, so a column added later
    reaches a caller without this class changing. The properties cover the ones
    a person reads first, and each returns ``None`` where the column was not
    requested or could not be filled.
    """

    query: str
    target: str
    values: dict[str, float | int | str] = field(default_factory=dict)

    def _number(self, name: str) -> float | None:
        value = self.values.get(name)
        return float(value) if isinstance(value, (int, float)) else None

    @property
    def identity(self) -> float | None:
        """Fraction of identical residues in the alignment, as Foldseek reports it."""

        return self._number("fident")

    @property
    def evalue(self) -> float | None:
        return self._number("evalue")

    @property
    def bits(self) -> float | None:
        return self._number("bits")

    @property
    def probability(self) -> float | None:
        return self._number("prob")

    @property
    def tm_score(self) -> float | None:
        """Foldseek's TM-score, or None when the query carried no alpha carbons."""

        return self._number("alntmscore")

    @property
    def lddt(self) -> float | None:
        """Foldseek's LDDT, or None when the query carried no alpha carbons."""

        return self._number("lddt")

    @property
    def target_source(self) -> tuple[str, str]:
        """What the target is, as ``(kind, identifier)``.

        ``("pdb", "1abc")`` means an experimentally determined structure, which
        is the hit worth most here, because the protein was expressed and
        purified by somebody. ``("alphafold", "P0A7B8")`` means another
        prediction: structural evidence, but not experimental evidence.
        """

        afdb = AFDB_TARGET.match(self.target)
        if afdb:
            return ("alphafold", afdb.group(1).upper())
        pdb = PDB_TARGET.match(self.target)
        if pdb:
            return ("pdb", pdb.group(1).lower())
        return ("unknown", self.target)

    @property
    def is_experimental(self) -> bool:
        """True when the hit is a structure somebody determined experimentally."""

        return self.target_source[0] == "pdb"

    def as_row(self) -> dict:
        kind, identifier = self.target_source
        row: dict = {
            "Target": self.target,
            "Kind": {"pdb": "experimental (PDB)", "alphafold": "predicted (AlphaFold)"}.get(
                kind, "unknown"
            ),
            "Identifier": identifier,
        }
        if self.identity is not None:
            row["Sequence identity"] = f"{self.identity * 100:.1f}%"
        if self.tm_score is not None:
            row["TM-score"] = round(self.tm_score, 3)
        if self.lddt is not None:
            row["LDDT"] = round(self.lddt, 3)
        if self.probability is not None:
            row["Probability"] = round(self.probability, 3)
        if self.evalue is not None:
            row["E-value"] = f"{self.evalue:.2g}"
        return row


def parse_hits(text: str, fields=None, *, prostt5: bool = False) -> tuple[HomologyHit, ...]:
    """Foldseek's tab-separated output as typed records.

    ``fields`` names the columns in the order they were asked for; with none
    given, Foldseek's documented default order is assumed. A row with the wrong
    number of columns is skipped rather than guessed at -- a misaligned row
    would put one protein's score against another's name.
    """

    names = tuple(fields) if fields else DEFAULT_FIELDS
    if prostt5 and not fields:
        names = SEQUENCE_FIELDS
    hits: list[HomologyHit] = []
    for line in str(text or "").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        columns = line.rstrip("\n").split("\t")
        if len(columns) != len(names):
            continue
        values: dict[str, float | int | str] = {}
        for name, raw in zip(names, columns, strict=True):
            if name in INTEGER_FIELDS:
                try:
                    values[name] = int(raw)
                    continue
                except ValueError:
                    pass
            if name in NUMERIC_FIELDS:
                try:
                    values[name] = float(raw)
                    continue
                except ValueError:
                    pass
            values[name] = raw
        hits.append(
            HomologyHit(
                query=str(values.get("query", "")),
                target=str(values.get("target", "")),
                values=values,
            )
        )
    return tuple(hits)


def write_query_fasta(sequence: str, directory: str | Path, *, name: str = "query") -> Path:
    """The query sequence as a FASTA file in a directory the caller owns.

    Foldseek reads a file, not a string. The caller chooses the directory, so
    that nothing here decides where a person's sequence is written.
    """

    cleaned = "".join(str(sequence or "").split()).upper().rstrip("*")
    if not cleaned:
        raise ValueError("Enter a protein sequence before searching for structural homologs.")
    invalid = sorted({residue for residue in cleaned if not residue.isalpha()})
    if invalid:
        raise ValueError(
            "A protein sequence is expected here; this one also contains "
            + ", ".join(invalid)
            + "."
        )
    # No dot survives, so no ".." can: the name becomes a single file in the
    # directory the caller named, whatever was passed in.
    safe = re.sub(r"[^A-Za-z0-9_-]", "_", str(name) or "query") or "query"
    path = Path(directory) / f"{safe}.fasta"
    path.write_text(f">{safe}\n{cleaned}\n", encoding="utf-8")
    return path


def search(
    query: str | Path,
    target_db: str | Path,
    *,
    workdir: str | Path,
    prostt5_model: str | Path | None = None,
    fields=None,
    timeout_s: float = 900.0,
    run=subprocess.run,
) -> dict:
    """Run one Foldseek search and read the table back.

    ``query`` is a path: a structure file, or a FASTA when ``prostt5_model`` is
    given. ``workdir`` is a directory the caller owns, where the output table
    and Foldseek's temporary files go. The return carries the hits, the exact
    command, and everything needed to say what was searched and with what.

    Nothing raises because Foldseek was missing, slow or unhappy: the status
    says which, and the reason says what to do.
    """

    result: dict = {
        "status": "not_run",
        "method": "Foldseek easy-search",
        "mode": "sequence (ProstT5)" if prostt5_model else "structure",
        "target_database": str(target_db),
        "reason": "",
        "command": [],
        "hits": (),
        "limitations": LIMITATIONS,
    }
    try:
        executable = require_foldseek()
    except RuntimeError as problem:
        return dict(result, status="unavailable", reason=str(problem))

    if prostt5_model is not None and not Path(prostt5_model).exists():
        return dict(result, status="unavailable", reason=PROSTT5_MISSING)

    work = Path(workdir)
    work.mkdir(parents=True, exist_ok=True)
    output = work / "foldseek_hits.tsv"
    tmp_dir = work / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    try:
        chosen = resolve_fields(fields, prostt5=prostt5_model is not None)
    except ValueError as problem:
        return dict(result, status="refused", reason=str(problem))

    command = easy_search_command(
        query,
        target_db,
        output,
        tmp_dir,
        prostt5_model=prostt5_model,
        fields=chosen,
        executable=executable,
    )
    result = dict(
        result,
        command=command,
        fields=chosen,
        version=foldseek_version(run=run),
    )

    try:
        done = run(
            command,
            capture_output=True,
            text=True,
            encoding="utf-8",
            timeout=timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return dict(
            result,
            status="timed_out",
            reason=(
                f"The search passed its {timeout_s:g} second limit. A first search against a "
                "large database spends most of its time reading the database from disk."
            ),
        )
    except (OSError, ValueError) as problem:
        return dict(result, status="failed", reason=str(problem))

    if getattr(done, "returncode", 1) != 0:
        detail = (getattr(done, "stderr", "") or "").strip().splitlines()
        return dict(
            result,
            status="failed",
            reason=(detail[-1] if detail else "Foldseek exited without explaining why."),
        )

    try:
        table = output.read_text(encoding="utf-8")
    except OSError as problem:
        return dict(result, status="failed", reason=f"The search wrote no table to read ({problem}).")

    hits = parse_hits(table, chosen, prostt5=prostt5_model is not None)
    return dict(
        result,
        status="completed",
        hits=hits,
        experimental_hits=tuple(hit for hit in hits if hit.is_experimental),
    )


PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DATABASE_ANNOTATION,
            statement=(
                "Structural homologs were found by Foldseek, which CloneOne runs "
                "but does not carry, against a database the person downloaded."
            ),
            method="Foldseek easy-search over its 3Di structural alphabet",
            source_id="van_kempen_2024",
            limitations=(
                "Every score is Foldseek's. A hit is evidence about a relative: that a "
                "structural homolog was expressed, purified and solved says the fold can "
                "be handled, not that this construct will express or stay soluble. What "
                "is found depends on which database was downloaded and when."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "A plain amino-acid sequence was searched structurally by "
                "translating it into Foldseek's structural alphabet with ProstT5."
            ),
            method="Foldseek easy-search with --prostt5-model, from a FASTA query",
            source_id="prostt5_2024",
            limitations=(
                "ProstT5 predicts no coordinates, so nothing in this mode is a predicted "
                "structure of the sequence. Without alpha carbons Foldseek reports no "
                "TM-score and no LDDT, and CloneOne refuses to request them rather than "
                "showing an empty column."
            ),
        ),
    ),
    source_ids=("van_kempen_2024", "prostt5_2024"),
)
