"""Reaching AlphaFold DB for a model CloneOne does not compute.

CloneOne cannot run AlphaFold. AlphaFold 2 needs a GPU and a terabyte-scale
sequence database, and bundling either would end this application's promise to
work offline from a small installer. What CloneOne can do is read a model that
AlphaFold has already produced: EMBL-EBI's AlphaFold Protein Structure Database
holds predictions for the UniProt sequence space and serves them under CC BY
4.0, for academic and commercial use alike.

That distinction is kept everywhere in this module and everywhere the result is
shown. **CloneOne does not predict a structure. It reads a prediction someone
else published, and says whose it is.**

Two ways in, and the offline one comes first
--------------------------------------------
:func:`confidence_from_pdb` takes the text of a model file and needs no
network, no key and no account. Anyone can download a model from
``alphafold.ebi.ac.uk`` in a browser, or hold one from an earlier release, and
hand CloneOne the file. This is the path the tests exercise and the path a
reproducible record should prefer, because a file can be archived beside the
result and a lookup cannot.

:func:`lookup` is the convenience: it asks AlphaFold DB which model belongs to
a UniProt accession. **It sends the accession and nothing else.** No sequence,
no file name, no library content and no identifier of yours goes with it, the
request follows no redirects, and CloneOne names itself generically rather than
carrying anything about you. Everything in this module works without it; the
lookup simply saves a trip to a browser.

Why the file, and not the API's own numbers
-------------------------------------------
Per-residue confidence is read out of the model file's B-factor column, which
is where AlphaFold DB puts pLDDT, and not out of the lookup response. The file
format is stable in a way the endpoint's field names are not -- EBI has
announced breaking changes to the prediction endpoint -- so the number that
carries the science comes from the artefact, and the endpoint is used only to
find out which artefact to ask for.

What the numbers mean, and what they do not, is in
:mod:`cloneone.services.structure_confidence`. This module only gets them.

Sources
-------
- Varadi M, Anyango S, Deshpande M, et al. AlphaFold Protein Structure
  Database. Nucleic Acids Res 2022;50(D1):D439-D444.
- Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure
  prediction with AlphaFold. Nature 2021;596(7873):583-589.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance
from cloneone.services.structure_confidence import ResidueConfidence

BASE_URL = "https://alphafold.ebi.ac.uk"
PREDICTION_PATH = "/api/prediction/{accession}"
#: Sent instead of anything identifying. CloneOne names the program and no user.
USER_AGENT = "CloneOne (molecular design workspace; structure lookup)"
DATA_LICENCE = "CC BY 4.0"
TIMEOUT_S = 15.0
#: A model file large enough to be a mistake rather than a protein. The largest
#: AlphaFold DB entries are a few megabytes; this is a ceiling, not a target.
MAX_MODEL_BYTES = 64 * 1024 * 1024

#: UniProtKB's own accession pattern, as published in its documentation.
ACCESSION = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)

#: Three-letter residue names to one letter, for reporting which residue a
#: confidence value belongs to. Biopython already carries the table.
try:  # pragma: no cover - the fallback is for a build without Biopython
    from Bio.Data.IUPACData import protein_letters_3to1

    THREE_TO_ONE = {name.upper(): letter for name, letter in protein_letters_3to1.items()}
except ImportError:  # pragma: no cover
    THREE_TO_ONE = {}

OFFLINE_NOTE = (
    "The AlphaFold DB lookup needs the network. Nothing else here does: download the "
    "model from alphafold.ebi.ac.uk yourself and open the file instead, and the same "
    "confidence profile is read with no request made."
)

CITATIONS = (
    "Varadi M, Anyango S, Deshpande M, et al. Nucleic Acids Res 2022;50(D1):D439-D444.",
    "Jumper J, Evans R, Pritzel A, et al. Nature 2021;596(7873):583-589.",
)
LIMITATIONS = (
    (
        "The model is AlphaFold's, served by EMBL-EBI under CC BY 4.0. CloneOne runs no "
        "structure prediction and claims none of this work as its own."
    ),
    (
        "AlphaFold DB covers UniProt sequences. A construct of yours -- insert plus tag "
        "plus linker, or an engineered or novel sequence -- has no entry, and the model "
        "for an insert's parent protein does not contain what you added to it."
    ),
    (
        "A model carries no host, no vector, no temperature and no induction. It is not "
        "evidence that the protein expressed, folded or stayed soluble in anyone's hands."
    ),
    (
        "Per-residue confidence is read from the B-factor column of the model file, which "
        "is where AlphaFold DB places pLDDT. A structure from elsewhere may use that "
        "column for a real B-factor, which is a different quantity entirely."
    ),
)


@dataclass(frozen=True)
class ModelRecord:
    """Which AlphaFold model belongs to an accession, as AlphaFold DB reports it.

    Only the fields CloneOne uses are read, and a missing field is left empty
    rather than guessed at, so a change to the endpoint loses a detail instead
    of breaking the lookup.
    """

    accession: str
    entry_id: str = ""
    description: str = ""
    gene: str = ""
    organism: str = ""
    sequence: str = ""
    version: str = ""
    created_on: str = ""
    pdb_url: str = ""
    cif_url: str = ""
    licence: str = DATA_LICENCE

    def as_rows(self) -> list[dict]:
        labelled = (
            ("UniProt accession", self.accession),
            ("AlphaFold DB entry", self.entry_id),
            ("Protein", self.description),
            ("Gene", self.gene),
            ("Organism", self.organism),
            ("Model version", self.version),
            ("Model created", self.created_on),
            ("Modelled residues", str(len(self.sequence)) if self.sequence else ""),
            ("Data licence", self.licence),
        )
        return [{"Field": name, "Value": value} for name, value in labelled if value]


@dataclass(frozen=True)
class Lookup:
    """The outcome of asking AlphaFold DB about an accession.

    ``status`` is one of ``completed``, ``not_found``, ``refused``,
    ``unavailable`` or ``failed``. A caller shows ``reason`` whenever the
    status is not ``completed``; nothing here raises because the network was
    not there.
    """

    status: str
    accession: str = ""
    reason: str = ""
    record: ModelRecord | None = None
    source: str = "AlphaFold Protein Structure Database (EMBL-EBI)"
    sent: tuple[str, ...] = field(default=())

    @property
    def completed(self) -> bool:
        return self.status == "completed"


def normalise_accession(accession: str) -> str:
    """An accession in the form UniProt writes it, or an error saying why not.

    An isoform suffix is refused rather than quietly trimmed: AlphaFold DB
    models the canonical sequence, and silently answering about a different
    molecule than the one asked about is the mistake worth preventing.
    """

    text = "".join(str(accession or "").split()).upper()
    if not text:
        raise ValueError("Enter a UniProt accession, for example P0A7B8.")
    if "-" in text:
        raise ValueError(
            f"{text} names an isoform. AlphaFold DB models the canonical sequence, so ask "
            f"for {text.split('-')[0]} and read the result as being about that sequence."
        )
    if not ACCESSION.match(text):
        raise ValueError(
            f"{text} is not a UniProt accession. An accession looks like P0A7B8 or "
            "A0A023GPI8; a gene name, a PDB id or a protein name will not resolve here."
        )
    return text


def prediction_url(accession: str) -> str:
    """Where the lookup for one accession goes. Built here so a test can read it."""

    return BASE_URL + PREDICTION_PATH.format(accession=normalise_accession(accession))


def parse_prediction(payload: str | bytes | list | dict, accession: str) -> ModelRecord | None:
    """One :class:`ModelRecord` from an AlphaFold DB prediction response.

    Tolerant by design: unknown fields are ignored and absent ones are left
    empty, because the endpoint's shape is EBI's to change and a lost label is
    a smaller failure than a refusal to read the model at all.
    """

    data = payload
    if isinstance(data, (str, bytes)):
        try:
            data = json.loads(data)
        except (ValueError, TypeError):
            return None
    if isinstance(data, dict):
        data = [data]
    if not isinstance(data, list) or not data:
        return None
    entry = data[0]
    if not isinstance(entry, dict):
        return None

    def text(*names: str) -> str:
        for name in names:
            value = entry.get(name)
            if isinstance(value, (str, int, float)) and str(value).strip():
                return str(value).strip()
        return ""

    return ModelRecord(
        accession=text("uniprotAccession") or accession,
        entry_id=text("entryId"),
        description=text("uniprotDescription"),
        gene=text("gene"),
        organism=text("organismScientificName"),
        sequence=text("uniprotSequence").upper(),
        version=text("latestVersion", "modelEntityId"),
        created_on=text("modelCreatedDate"),
        pdb_url=text("pdbUrl"),
        cif_url=text("cifUrl"),
    )


def _requests_fetch(url: str, *, timeout_s: float):
    """The default way out. Kept in one place so every caller can replace it."""

    import requests

    response = requests.get(
        url,
        timeout=timeout_s,
        allow_redirects=False,
        headers={"User-Agent": USER_AGENT, "Accept": "application/json, text/plain"},
    )
    return response.status_code, response.text


def lookup(accession: str, *, fetch=None, timeout_s: float = TIMEOUT_S) -> Lookup:
    """Ask AlphaFold DB which model belongs to a UniProt accession.

    ``fetch`` is a callable taking a URL and a ``timeout_s`` keyword and
    returning ``(status_code, text)``. The default uses ``requests``. Passing
    one is how a test, or a caller that wants its own transport, keeps this
    module off the network.
    """

    try:
        clean = normalise_accession(accession)
    except ValueError as problem:
        return Lookup(status="refused", accession=str(accession or ""), reason=str(problem))

    caller = fetch or _requests_fetch
    try:
        status_code, body = caller(prediction_url(clean), timeout_s=timeout_s)
    except ImportError:
        return Lookup(
            status="unavailable",
            accession=clean,
            reason="The lookup needs the requests package, which is missing. " + OFFLINE_NOTE,
        )
    except OSError as problem:
        return Lookup(
            status="unavailable",
            accession=clean,
            reason=f"AlphaFold DB could not be reached ({problem}). " + OFFLINE_NOTE,
        )

    sent = (f"UniProt accession {clean}",)
    if status_code == 404:
        return Lookup(
            status="not_found",
            accession=clean,
            sent=sent,
            reason=(
                f"AlphaFold DB holds no model for {clean}. Predictions cover UniProt "
                "sequences; an engineered, novel or tagged sequence will not be there."
            ),
        )
    if status_code in (301, 302, 303, 307, 308):
        return Lookup(
            status="failed",
            accession=clean,
            sent=sent,
            reason=(
                "The lookup was redirected, and CloneOne does not follow redirects on a "
                "request made on your behalf. " + OFFLINE_NOTE
            ),
        )
    if status_code != 200:
        return Lookup(
            status="failed",
            accession=clean,
            sent=sent,
            reason=f"AlphaFold DB answered with status {status_code}. " + OFFLINE_NOTE,
        )

    record = parse_prediction(body, clean)
    if record is None:
        return Lookup(
            status="failed",
            accession=clean,
            sent=sent,
            reason=(
                "AlphaFold DB's answer could not be read as a prediction record. "
                + OFFLINE_NOTE
            ),
        )
    return Lookup(status="completed", accession=clean, record=record, sent=sent)


def is_alphafold_url(url: str) -> bool:
    """True when a URL is one of AlphaFold DB's own, on https.

    The lookup response names the file to download, and that name is not
    CloneOne's. A URL taken from a response and fetched without checking is a
    URL someone else chooses; this keeps the second request on the same host
    the first one went to, which is the host PRIVACY.md names.
    """

    text = str(url or "").strip()
    if not text.startswith("https://"):
        return False
    host = text[len("https://") :].split("/", 1)[0].split("@")[-1].lower()
    return host == "alphafold.ebi.ac.uk"


def fetch_model(url: str, *, fetch=None, timeout_s: float = TIMEOUT_S) -> dict:
    """The text of a model file from AlphaFold DB.

    ``url`` is the one the lookup reported. It is checked against AlphaFold DB's
    own host before anything is requested, and a URL anywhere else is refused
    rather than followed. Nothing of the person's is sent: the request is a plain
    GET of a public file.
    """

    result = {"status": "not_run", "url": str(url or ""), "reason": "", "text": ""}
    if not is_alphafold_url(url):
        return dict(
            result,
            status="refused",
            reason=(
                "That model URL is not on alphafold.ebi.ac.uk. CloneOne fetches a model "
                "only from AlphaFold DB itself, and does not follow a link to anywhere "
                "else. " + OFFLINE_NOTE
            ),
        )
    caller = fetch or _requests_fetch
    try:
        status_code, body = caller(str(url), timeout_s=timeout_s)
    except ImportError:
        return dict(
            result,
            status="unavailable",
            reason="The download needs the requests package, which is missing. " + OFFLINE_NOTE,
        )
    except OSError as problem:
        return dict(
            result,
            status="unavailable",
            reason=f"The model could not be downloaded ({problem}). " + OFFLINE_NOTE,
        )
    if status_code != 200:
        return dict(
            result,
            status="failed",
            reason=f"AlphaFold DB answered with status {status_code}. " + OFFLINE_NOTE,
        )
    if len(body or "") > MAX_MODEL_BYTES:
        return dict(
            result,
            status="failed",
            reason="The downloaded file is far larger than any AlphaFold model; not read.",
        )
    return dict(result, status="completed", text=body or "")


def confidence_from_pdb(text: str | bytes) -> tuple[ResidueConfidence, ...]:
    """Per-residue confidence from the text of an AlphaFold model file.

    One value per residue, taken from the B-factor column of each alpha carbon,
    in the order the file lists them. No network, no subprocess, nothing
    installed: this is the path that works offline and the one under test.

    Raises ``ValueError`` when the file holds no alpha carbons, or when the
    column does not hold something on the 0-100 pLDDT scale -- an experimental
    structure's real B-factors must not be read as confidence.
    """

    if isinstance(text, bytes):
        if len(text) > MAX_MODEL_BYTES:
            raise ValueError("That file is far larger than any AlphaFold model; not read.")
        text = text.decode("utf-8", errors="replace")
    if len(text) > MAX_MODEL_BYTES:
        raise ValueError("That file is far larger than any AlphaFold model; not read.")

    residues: list[ResidueConfidence] = []
    seen: set[tuple[str, int]] = set()
    for line in str(text or "").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if len(line) < 66:
            continue
        if line[12:16].strip() != "CA":
            continue
        chain = line[21:22].strip()
        try:
            position = int(line[22:26])
            confidence = float(line[60:66])
        except ValueError:
            continue
        # An altloc or a second chain would otherwise report a residue twice,
        # and a duplicated position would shift every segment after it.
        key = (chain, position)
        if key in seen:
            continue
        seen.add(key)
        name = line[17:20].strip().upper()
        residues.append(
            ResidueConfidence(
                position=position,
                residue=THREE_TO_ONE.get(name, "X"),
                confidence=confidence,
            )
        )

    if not residues:
        raise ValueError(
            "No alpha carbons were found in that file, so it carries no per-residue "
            "confidence. An AlphaFold model in PDB format is what this reads."
        )
    out_of_range = [item for item in residues if not 0.0 <= item.confidence <= 100.0]
    if out_of_range:
        raise ValueError(
            "The B-factor column of that file is not on the 0-100 pLDDT scale, so it is "
            "not AlphaFold confidence. An experimental structure's B-factors measure "
            "atomic displacement and mean something else; they are not read here."
        )
    return tuple(residues)


PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DATABASE_ANNOTATION,
            statement=(
                "A predicted structure was read from the AlphaFold Protein "
                "Structure Database. CloneOne did not predict it."
            ),
            method="AlphaFold DB entry for a UniProt accession, served by EMBL-EBI under CC BY 4.0",
            source_id="varadi_2022",
            limitations=(
                "AlphaFold DB covers UniProt sequences. A tagged, engineered or novel "
                "construct has no entry, and the parent protein's model does not contain "
                "what was added to it. A model is not evidence of expression."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "Per-residue confidence was read from the B-factor column of the "
                "model file, where AlphaFold DB stores pLDDT."
            ),
            method="pLDDT from the alpha-carbon B-factor column of an AlphaFold model",
            source_id="jumper_2021",
            limitations=(
                "The reading is refused unless the column is on the 0-100 scale, because "
                "an experimental structure's B-factors are a different quantity. The "
                "model is AlphaFold's and the confidence is its own."
            ),
        ),
    ),
    source_ids=("varadi_2022", "jumper_2021"),
)
