"""Shared recipient catalogue and explicit, bounded custom-host resolution.

Identity, expression context and codon evidence are separate. A taxonomic match
does not authenticate a codon-frequency table or predict expression yield.
"""
import json
import re
from copy import deepcopy
from datetime import datetime, timezone

import requests
from defusedxml.ElementTree import fromstring

# A taxonomy record is a few kilobytes. The ceiling exists so that an
# unexpected answer cannot be read without limit, and it is applied while the
# body is being read rather than afterwards: `response.content` on a
# non-streaming request has already downloaded and buffered everything, so a
# check against its length rejects an oversized answer only after paying for
# it. On a shared 1 GB process serving every session, that is the one thing
# the ceiling was meant to prevent.
MAX_TAXONOMY_RESPONSE_BYTES = 1_000_000
TAXONOMY_CHUNK_BYTES = 8192

HOST_CATALOG = {}


def _add(name, system, group, organism, *, profile="", aliases=(), note="", code=None):
    HOST_CATALOG[name] = dict(name=name, system=system, group=group, organism=organism,
        profile=profile, aliases=list(aliases), note=note,
        genetic_code=code or (11 if system == "prokaryotic" else 1))


for name, aliases, note in [
    ("E. coli BL21(DE3)", ("BL21", "BL21(DE3)", "E. coli B", "E. coli B-strain"), "B-strain context; promoter/polymerase compatibility must be checked in the vector."),
    ("E. coli Rosetta(DE3)", ("Rosetta", "Rosetta(DE3)"), "BL21 derivative with supplemental tRNAs; this preset does not model its tRNA supply."),
    ("E. coli C41(DE3) / C43(DE3)", ("C41(DE3)", "C43(DE3)"), "B-strain derivatives; their expression phenotype is not a separate codon-frequency table."),
    ("E. coli Lemo21(DE3)", ("Lemo21", "Lemo21(DE3)"), "BL21 derivative; expression regulation is construct and culture dependent."),
]:
    _add(name, "prokaryotic", "Bacterium", "Escherichia coli", profile="E. coli BL21(DE3)", aliases=aliases, note=note)
_add("E. coli K-12", "prokaryotic", "Bacterium", "Escherichia coli", profile="E. coli K-12", aliases=("K12", "K-12", "E. coli K12", "E. coli K-12 / MG1655"))
_add("E. coli HT115(DE3)", "prokaryotic", "Bacterium", "Escherichia coli", aliases=("HT115(DE3)",), note="Legacy RNA host: RNase-III-deficient T7 dsRNA production context; validate the selected vector.")
_add("E. coli Origami (K-12)", "prokaryotic", "Bacterium", "Escherichia coli", profile="E. coli K-12", aliases=("Origami",), note="Oxidizing-cytoplasm context; Origami B is a different B-strain derivative.")
_add("E. coli Nissle 1917", "prokaryotic", "Bacterium", "Escherichia coli", aliases=("Nissle", "EcN"), note="Probiotic strain context; no Nissle-specific codon table is bundled.")
for name, organism, aliases in [
    ("Bacillus subtilis", "Bacillus subtilis", ("B. subtilis",)),
    ("Bacillus megaterium", "Priestia megaterium", ("Priestia megaterium", "B. megaterium")),
    ("Corynebacterium glutamicum", "Corynebacterium glutamicum", ("C. glutamicum",)),
    ("Lactococcus cremoris NZ9000", "Lactococcus cremoris", ("Lactococcus lactis NZ9000", "NZ9000")),
    ("Lactiplantibacillus plantarum", "Lactiplantibacillus plantarum", ("Lactobacillus plantarum",)),
    ("Bifidobacterium longum", "Bifidobacterium longum", ()),
    ("Pseudomonas putida", "Pseudomonas putida", ()),
    ("Streptomyces lividans", "Streptomyces lividans", ()),
]:
    _add(name, "prokaryotic", "Bacterium", organism, aliases=aliases)
_add("Haloferax volcanii", "prokaryotic", "Archaeon", "Haloferax volcanii", note="Archaeal translation/leaderless-transcript and salt context require a host-specific construct.")
_add("Sulfolobus acidocaldarius", "prokaryotic", "Archaeon", "Sulfolobus acidocaldarius", note="Archaeal expression context; bacterial RBS assumptions are not transferable.")
_add("General bacterial host", "prokaryotic", "Bacterium", "", note="General sequence constraints only; no species or strain is inferred.")
for name, organism, profile, aliases in [
    ("Saccharomyces cerevisiae", "Saccharomyces cerevisiae", "Saccharomyces cerevisiae", ("S. cerevisiae",)),
    ("Komagataella phaffii", "Komagataella phaffii", "Komagataella phaffii", ("Pichia pastoris", "Pichia", "K. phaffii", "Komagataella phaffii (Pichia pastoris)")),
    ("K. phaffii GS115 / X-33", "Komagataella phaffii", "Komagataella phaffii", ("GS115", "X-33")),
    ("K. phaffii KM71H", "Komagataella phaffii", "Komagataella phaffii", ("KM71H",)),
    ("Kluyveromyces lactis", "Kluyveromyces lactis", "", ("K. lactis",)),
    ("Yarrowia lipolytica", "Yarrowia lipolytica", "", ("Y. lipolytica",)),
    ("Schizosaccharomyces pombe", "Schizosaccharomyces pombe", "", ("S. pombe",)),
]:
    _add(name, "eukaryotic", "Yeast", organism, profile=profile, aliases=aliases)
for name, organism, profile, aliases in [
    ("Sf9 / Sf21", "Spodoptera frugiperda", "Sf9 / Sf21", ("Sf9", "Sf21")),
    ("High Five", "Trichoplusia ni", "High Five", ("BTI-Tn-5B1-4",)),
    ("Drosophila S2", "Drosophila melanogaster", "", ("S2",)),
]:
    _add(name, "eukaryotic", "Insect", organism, profile=profile, aliases=aliases)
for name, organism, profile, aliases in [
    ("HEK293", "Homo sapiens", "HEK293", ("HEK-293",)),
    ("HEK293T", "Homo sapiens", "HEK293", ("293T",)),
    ("HeLa", "Homo sapiens", "", ()),
    ("K562", "Homo sapiens", "", ()),
    ("Expi293 / HEK293F", "Homo sapiens", "HEK293", ("Expi293", "293F", "HEK293F")),
    ("CHO", "Cricetulus griseus", "CHO", ()),
    ("CHO-K1", "Cricetulus griseus", "CHO", ("CHOK1",)),
    ("CHO-S / ExpiCHO", "Cricetulus griseus", "CHO", ("CHO-S", "ExpiCHO")),
    ("NS0", "Mus musculus", "", ()),
    ("SP2/0", "Mus musculus", "", ()),
    ("BHK-21", "Mesocricetus auratus", "", ("BHK21",)),
    ("Vero", "Chlorocebus sabaeus", "", ()),
    ("COS-7", "Chlorocebus aethiops", "", ("COS7",)),
    ("HepG2", "Homo sapiens", "HEK293", ()),
    ("MDCK", "Canis lupus familiaris", "", ()),
    ("Human iPSC / organoid", "Homo sapiens", "HEK293", ("human organoid", "human iPSC")),
]:
    _add(name, "eukaryotic", "Mammal", organism, profile=profile, aliases=aliases,
         note="Cell lineage and culture state affect processing. A shared species preset does not model this cell line or organoid.")
_add("General mammalian cells", "eukaryotic", "Mammal", "", note="Select a species/cell line for taxon-specific evidence.")
_add("Chlamydomonas reinhardtii (nuclear)", "eukaryotic", "Alga", "Chlamydomonas reinhardtii", aliases=("Chlamydomonas", "Chlamydomonas reinhardtii"), note="Nuclear expression; intron-mediated expression and organelle targeting require construct-specific evidence.")
_add("Chlamydomonas reinhardtii (chloroplast)", "eukaryotic", "Alga", "Chlamydomonas reinhardtii", code=11, note="Chloroplast code and regulatory context; nuclear secretion assumptions do not apply.")
_add("Chlorella vulgaris", "eukaryotic", "Alga", "Chlorella vulgaris")
_add("Zebrafish (Danio rerio)", "eukaryotic", "Fish", "Danio rerio", aliases=("zebrafish", "Danio rerio"), note="Whole-organism or fish-cell context must be specified; this is not a general production-cell yield recommendation.")


def _normal(value):
    return re.sub(r"[^a-z0-9]", "", str(value).casefold())


def host_choices(system):
    if system not in {"prokaryotic", "eukaryotic"}:
        raise ValueError("Choose Prokaryotic or Eukaryotic first.")
    return [name for name, meta in HOST_CATALOG.items() if meta["system"] == system]


def resolve_host(name, system=None, *, taxonomy=None):
    """Resolve exact curated aliases or explicit NCBI lineage evidence, never fuzzy guesses."""
    matches = [m for n, m in HOST_CATALOG.items()
               if _normal(name) in {_normal(n), *map(_normal, m["aliases"])}]
    if len(matches) == 1:
        result = deepcopy(matches[0])
        result.update(status="resolved", requested_name=name, identity_method="Curated host/alias catalogue")
    elif taxonomy:
        scientific = taxonomy.get("scientific_name", "")
        lineage = list(taxonomy.get("lineage", [])) + [scientific]
        if "Bacteria" in lineage: major, group = "prokaryotic", "Bacterium"
        elif "Archaea" in lineage: major, group = "prokaryotic", "Archaeon"
        elif "Eukaryota" in lineage:
            major = "eukaryotic"
            group = next((g for taxon, g in [("Mammalia", "Mammal"), ("Insecta", "Insect"),
                ("Saccharomycetes", "Yeast"), ("Schizosaccharomycetes", "Yeast"),
                ("Chlorophyta", "Alga"), ("Actinopterygii", "Fish")] if taxon in lineage), "Other eukaryote")
        else:
            raise ValueError("The supplied taxonomy does not identify a cellular expression host.")
        # Use the closest ancestor with a curated profile only when the match is
        # unambiguous. Multiple strain presets at one taxon remain unresolved.
        profiles = set()
        matched_taxon = ""
        for taxon in reversed(lineage):
            profiles = {m["profile"] for m in HOST_CATALOG.values()
                        if m["organism"] == taxon and m["profile"] and m["system"] == major}
            if profiles:
                matched_taxon = taxon
                break
        profile = next(iter(profiles)) if len(profiles) == 1 else ""
        result = dict(name=str(name).strip(), requested_name=name, organism=scientific, system=major, group=group,
            profile=profile, genetic_code=int(taxonomy.get("genetic_code", 11 if major == "prokaryotic" else 1)),
            note="Taxonomy identifies the organism, not the cell line's expression phenotype.", status="resolved",
            identity_method="NCBI Taxonomy exact-name lookup", taxonomy=deepcopy(taxonomy),
            matched_taxon=matched_taxon, aliases=[])
    else:
        return dict(status="unresolved", requested_name=name, system=system or "", profile="",
                    explanation="Enter a specific strain, species or cell line and validate its identity. No default host has been selected.")
    if system and result["system"] != system:
        raise ValueError(f"{name} belongs to {result['system']}, which conflicts with the selected recipient category.")
    profile = result["profile"]
    result["profile_kind"] = "heuristic preset" if profile == result["name"] else "surrogate heuristic preset" if profile else "sequence constraints only"
    result["explanation"] = (
        f"Recipient: {result['name']} ({result['group']}). Codon basis: {profile}; {result['profile_kind']}. "
        "This is a compact preferred-codon map, not measured strain/cell-line frequencies or a predicted yield."
        if profile else f"Recipient: {result['name']} ({result['group']}). No supported codon-frequency profile is available. "
        "Optimization can check sequence constraints; provide a documented host table for frequency-based design.")
    if profile in {"E. coli BL21(DE3)", "E. coli K-12", "Sf9 / Sf21", "High Five", "HEK293", "CHO"}:
        result["explanation"] += " Existing presets share values within the BL21/K-12, Sf9/High Five and HEK293/CHO pairs; they do not model differences between those hosts."
    return result


def lookup_host_taxonomy(name, *, get=requests.get):
    """Explicit UI action sends the name only; bounded responses, no sequence upload."""
    name = " ".join(str(name).split())
    if not 3 <= len(name) <= 160 or re.search(r'[\[\]"<>\x00-\x1f]', name):
        raise ValueError("Enter a specific scientific organism name (3–160 characters).")
    def fetch(endpoint, params):
        """Return the body as bytes, refusing to read past the ceiling."""
        response = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + endpoint,
            params=params, timeout=(5, 15), allow_redirects=False, stream=True)
        try:
            response.raise_for_status()
            if response.status_code != 200:
                raise ValueError("Taxonomy lookup returned an unexpected or oversized response.")
            # Content-Length first, when it is there: it saves reading a body
            # that announces itself as too large. It can also lie, so the
            # ceiling is still applied to what actually arrives.
            declared = str((getattr(response, "headers", None) or {}).get("Content-Length") or "").strip()
            if declared.isdigit() and int(declared) > MAX_TAXONOMY_RESPONSE_BYTES:
                raise ValueError("Taxonomy lookup returned an unexpected or oversized response.")
            body = bytearray()
            for chunk in response.iter_content(TAXONOMY_CHUNK_BYTES):
                if not chunk:
                    continue
                body.extend(chunk)
                if len(body) > MAX_TAXONOMY_RESPONSE_BYTES:
                    raise ValueError("Taxonomy lookup returned an unexpected or oversized response.")
            return bytes(body)
        finally:
            # A streamed response holds its connection until it is released.
            close = getattr(response, "close", None)
            if callable(close):
                close()
    search = json.loads(fetch("esearch.fcgi", {"db":"taxonomy", "term":f'"{name}"[All Names]', "retmode":"json", "retmax":2}))["esearchresult"]
    if int(search.get("count", 0)) != 1:
        raise ValueError("The name is missing or ambiguous in NCBI Taxonomy. Specify the scientific species/strain name; no nearest-host guess was applied.")
    taxid = search["idlist"][0]
    root = fromstring(fetch("efetch.fcgi", {"db":"taxonomy", "id":taxid, "retmode":"xml"}))
    node = root.find("Taxon")
    if node is None or node.findtext("TaxId") != taxid:
        raise ValueError("Taxonomy response identity could not be validated.")
    return dict(taxid=taxid, scientific_name=node.findtext("ScientificName"),
        lineage=[x.findtext("ScientificName") for x in node.findall("LineageEx/Taxon")],
        genetic_code=int(node.findtext("GeneticCode/GCId") or 1),
        source="https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=" + taxid,
        retrieved_at=datetime.now(timezone.utc).isoformat(), query=name)
