"""Restriction-enzyme registry used by CloneOne.

The conventional restriction-cloning workflow previously used a short hand-written
list.  CloneOne now builds its registry from Biopython's ``CommOnly`` batch, which
is generated from the REBASE data shipped with the installed Biopython release.
This keeps common commercial enzymes such as SalI, PstI, KpnI, etc. available
without maintaining an incomplete local catalog.
"""
from __future__ import annotations

from Bio.Restriction import CommOnly

IUPAC = set("ACGTRYSWKMBDHVN")


def _end_type(enzyme) -> str:
    if enzyme.is_blunt():
        return "blunt"
    if enzyme.is_5overhang():
        return "5' overhang"
    if enzyme.is_3overhang():
        return "3' overhang"
    return "unknown"


def _simple_overhang(enzyme) -> str:
    """Return an informative overhang sequence when it is inside the site.

    For enzymes that cut outside the recognition sequence (common among Type IIS
    enzymes), the overhang bases depend on flanking DNA and cannot be represented
    by the recognition site alone, so an empty string is returned.
    """
    site = str(enzyme.site).upper()
    fst5 = int(getattr(enzyme, "fst5", 0))
    ovhg = int(getattr(enzyme, "ovhg", 0))
    if ovhg == 0:
        return ""
    if ovhg < 0:  # 5' overhang
        start = fst5
        end = fst5 + abs(ovhg)
    else:  # 3' overhang
        start = fst5 - ovhg
        end = fst5
    if 0 <= start <= end <= len(site):
        value = site[start:end]
        return value if set(value) <= IUPAC else ""
    return ""


def _cuts_within_recognition_site(enzyme) -> bool:
    site_len = len(str(enzyme.site))
    fst5 = int(getattr(enzyme, "fst5", 0))
    # The second-strand coordinate in Biopython is measured from the opposite
    # side and is commonly negative for cutters within palindromic sites.
    fst3 = int(getattr(enzyme, "fst3", 0))
    return 0 <= fst5 <= site_len and -site_len <= fst3 <= site_len


def _unambiguous_site(site: str) -> bool:
    return bool(site) and set(site.upper()) <= set("ACGT")


def _build_registry() -> dict[str, dict]:
    registry: dict[str, dict] = {}
    for enzyme in sorted(CommOnly, key=lambda e: str(e)):
        name = str(enzyme)
        site = str(enzyme.site).upper()
        end_type = _end_type(enzyme)
        simple_site_addition = _cuts_within_recognition_site(enzyme) and _unambiguous_site(site) and bool(enzyme.is_palindromic())
        note_parts: list[str] = []
        if "ATG" in site:
            note_parts.append("Recognition sequence contains ATG; inspect reading-frame consequences when placed next to a CDS.")
        if not _cuts_within_recognition_site(enzyme):
            note_parts.append("Cuts outside its recognition sequence; use an assembly workflow that models flanking bases rather than simple terminal-site addition.")
        if not _unambiguous_site(site):
            note_parts.append("Recognition sequence contains IUPAC-degenerate bases; automatic terminal-site addition requires a concrete site choice.")
        if not bool(enzyme.is_palindromic()):
            note_parts.append("Recognition site is non-palindromic; CloneOne detects it but does not auto-build a conventional terminal-site PCR product from the name alone.")
        registry[name] = {
            "site": site,
            "cut_top": int(getattr(enzyme, "fst5", 0)),
            "cut_bottom": int(getattr(enzyme, "fst3", 0)),
            "end_type": end_type,
            "overhang": _simple_overhang(enzyme),
            "clamp": "GCGC",
            "note": " ".join(note_parts),
            "elucidate": str(enzyme.elucidate()),
            "suppliers": tuple(getattr(enzyme, "suppl", ()) or ()),
            "commercial": True,
            "simple_site_addition": simple_site_addition,
            "enzyme": enzyme,
        }
    return registry


ENZYMES = _build_registry()

# Common Type IIS choices retained as a focused Golden Gate menu.  They are also
# present in ENZYMES/CommOnly when supplied by the installed REBASE dataset.
TYPE_IIS = {
    name: {"site": ENZYMES[name]["site"], "note": "Type IIS Golden Gate enzyme."}
    for name in ("BsaI", "BsmBI", "AarI")
    if name in ENZYMES
}


def commercial_enzyme_names() -> list[str]:
    return list(ENZYMES)


def conventional_site_addition_names() -> list[str]:
    """Commercial enzymes CloneOne can model by adding the recognition site itself."""
    return [name for name, meta in ENZYMES.items() if meta.get("simple_site_addition")]
