"""Conservative protein expressibility profiling for CloneOne.

This module intentionally separates sequence-derived screening from database-backed
annotation. It does not claim to reproduce SignalP, DeepTMHMM, InterPro, Pfam,
CDD, UniProt, HHpred, PHROGs, or other external resources.
"""

from __future__ import annotations

import math
import re
from collections import Counter
from typing import Any

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance

HYDROPATHY = {
    "A": 1.8, "C": 2.5, "D": -3.5, "E": -3.5, "F": 2.8, "G": -0.4,
    "H": -3.2, "I": 4.5, "K": -3.9, "L": 3.8, "M": 1.9, "N": -3.5,
    "P": -1.6, "Q": -3.5, "R": -4.5, "S": -0.8, "T": -0.7, "V": 4.2,
    "W": -0.9, "Y": -1.3,
}

# Small, transparent motif screen. These are candidate patterns, not domain calls.
COMMON_MOTIFS = (
    ("P-loop NTP-binding candidate", re.compile(r"[AG]....GK[ST]"), "internal", "Functional motif candidate; confirm with CDD/Pfam/InterPro/HMM evidence."),
    ("HExxH metalloprotease candidate", re.compile(r"HE..H"), "internal", "Metal-binding/catalytic motif candidate; verify domain context before interpretation."),
    ("Cys2His2 zinc-finger-like candidate", re.compile(r"C.{2,4}C.{10,14}H.{3,5}H"), "eukaryotic", "Possible C2H2-like motif; requires domain/profile confirmation."),
    ("RGD recognition motif", re.compile(r"RGD"), "eukaryotic", "Short recognition motif; context and accessibility determine function."),
)

HOSTS = {
    "prokaryotic": ("E. coli cytoplasm", "E. coli periplasm", "Bacillus secretion", "User-defined prokaryotic host"),
    "eukaryotic": ("HEK293/HEK293T", "CHO", "Sf9/Sf21", "High Five", "S. cerevisiae", "Komagataella/Pichia", "User-defined eukaryotic host"),
}

ORIGINS = {
    "prokaryotic": ("Bacterial", "Archaeal", "Bacteriophage", "Other prokaryotic virus", "Unknown"),
    "eukaryotic": ("Mammalian", "Insect", "Yeast", "Filamentous fungus", "Plant", "Eukaryotic virus", "Unknown"),
}


def _window_hydropathy(seq: str, width: int = 19) -> list[tuple[int, int, float]]:
    if len(seq) < width:
        return []
    values = [HYDROPATHY.get(aa, 0.0) for aa in seq]
    out = []
    running = sum(values[:width])
    out.append((1, width, running / width))
    for i in range(width, len(values)):
        running += values[i] - values[i - width]
        out.append((i - width + 2, i + 1, running / width))
    return out


def _merge_regions(regions: list[tuple[int, int, float]], gap: int = 4) -> list[dict[str, Any]]:
    if not regions:
        return []
    merged: list[dict[str, Any]] = []
    for start, end, score in regions:
        if merged and start <= merged[-1]["end"] + gap:
            merged[-1]["end"] = max(merged[-1]["end"], end)
            merged[-1]["max_mean_hydropathy"] = max(merged[-1]["max_mean_hydropathy"], score)
        else:
            merged.append({"start": start, "end": end, "max_mean_hydropathy": score})
    return merged


def _hydrophobic_regions(seq: str) -> list[dict[str, Any]]:
    windows = [item for item in _window_hydropathy(seq) if item[2] >= 1.6]
    merged = _merge_regions(windows)
    return [r for r in merged if r["end"] - r["start"] + 1 >= 17]


def _low_complexity_regions(seq: str, width: int = 24) -> list[dict[str, Any]]:
    if len(seq) < width:
        return []
    candidates: list[tuple[int, int, float]] = []
    for i in range(len(seq) - width + 1):
        chunk = seq[i : i + width]
        counts = Counter(chunk)
        entropy = -sum((n / width) * math.log2(n / width) for n in counts.values())
        if entropy <= 2.3:
            candidates.append((i + 1, i + width, entropy))
    merged = _merge_regions([(a, b, 5.0 - e) for a, b, e in candidates], gap=5)
    return [{"start": r["start"], "end": r["end"], "evidence": "low sequence complexity"} for r in merged]


def _nglyc_sites(seq: str) -> list[int]:
    return [m.start() + 1 for m in re.finditer(r"(?=(N[^P][ST]))", seq)]


def _candidate_signal(seq: str, domain: str) -> dict[str, Any] | None:
    n = seq[:45]
    if len(n) < 15:
        return None
    hyd = _hydrophobic_regions(n)
    if not hyd:
        return None
    first = hyd[0]
    if first["start"] > 12:
        return None
    rr = re.search(r"RR", n[:15])
    return {
        "start": 1,
        "end": first["end"],
        "cleavage_site": None,
        "type": "Tat-like N-terminal signal candidate" if domain == "prokaryotic" and rr else "N-terminal secretion/signal-anchor candidate",
        "evidence": "N-terminal hydrophobic segment" + (" with twin-arginine-like motif" if rr else ""),
        "limitation": "Sequence-derived screen only; confirm with SignalP and a joint signal-peptide/TM predictor such as Phobius.",
    }


def _terminal_motifs(seq: str, domain: str) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    if domain == "prokaryotic" and len(seq) >= 20:
        n = seq[:35]
        lipobox = re.search(r"L[ASTVI][GAS]C", n)
        if lipobox:
            hits.append({"name": "lipobox-like candidate", "start": lipobox.start() + 1, "end": lipobox.end(), "interpretation": "Possible lipoprotein-processing context; verify with SignalP Sec/SPII prediction."})
    if domain == "eukaryotic":
        if seq[-4:] in {"KDEL", "HDEL", "RDEL"}:
            hits.append({"name": "ER retrieval motif candidate", "start": len(seq) - 3, "end": len(seq), "interpretation": "C-terminal KDEL/HDEL-like motif may affect secretory-pathway localization."})
        if re.fullmatch(r"[SA][KRH][LMI]", seq[-3:]):
            hits.append({"name": "PTS1-like peroxisomal targeting candidate", "start": len(seq) - 2, "end": len(seq), "interpretation": "Restricted C-terminal PTS1-like pattern; flanking residues, receptor and accessibility determine targeting."})
        if len(seq) >= 8 and re.search(r"[ST][A-Z][VIL]$", seq):
            hits.append({"name": "PDZ-binding-like C-terminal motif", "start": len(seq) - 2, "end": len(seq), "interpretation": "Short C-terminal recognition motif candidate; functional relevance depends on partner/context."})
    if domain == "prokaryotic":
        for match in re.finditer(r"LP.TG", seq):
            if match.start() < max(0, len(seq)-80):
                continue
            downstream=seq[match.end():]
            supported=bool(_hydrophobic_regions(downstream)) and sum(a in "KR" for a in seq[-10:]) >= 2
            hits.append({"name":"Cell-wall sorting signal candidate" if supported else "LPXTG-like terminal motif",
                "start":match.start()+1,"end":match.end(),
                "interpretation":"LPXTG motif with downstream hydrophobic segment and basic tail; compatible sortase/export machinery is required for cell-wall anchoring."
                    if supported else "Short LPXTG-like motif without complete sorting-signal context; does not establish cell-wall attachment."})
    return hits


def basic_cluster_regions(seq):
    """Weak NLS-like composition screen, shared by targeting and expression views."""
    intervals=[]
    for start in range(max(0,len(seq)-5)):
        if sum(a in "KR" for a in seq[start:start+6]) < 4:
            continue
        if intervals and start <= intervals[-1][1]:
            intervals[-1][1]=start+6
        else: intervals.append([start,start+6])
    return intervals


def _motifs(seq: str, domain: str) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    for name, pattern, scope, note in COMMON_MOTIFS:
        if scope not in {"internal", domain}:
            continue
        for i in range(len(seq)):
            match=pattern.match(seq,i)
            if match:
                hits.append({"name": name, "start": match.start() + 1, "end": match.end(), "sequence": match.group(), "interpretation": note})
    return hits


def _host_assessment(domain: str, host: str, features: dict[str, Any]) -> dict[str, Any]:
    signal = bool(features.get("signal_peptide_candidate"))
    tm_count = len(features.get("tm_candidates", []))
    cysteine_count = features.get("cysteine_count", 0)
    glyco_count = len(features.get("n_glycosylation_sequons", []))
    low_complexity = len(features.get("low_complexity_regions", []))
    reasons: list[str] = []
    concerns: list[str] = []

    rating = "Compatible with caveats"
    if domain == "prokaryotic":
        if host == "E. coli cytoplasm":
            if tm_count:
                concerns.append("Integral-membrane/topology-like hydrophobic regions may limit soluble full-length cytoplasmic expression.")
            if signal:
                concerns.append("An N-terminal export/signal candidate suggests the native protein may not be a cytosolic protein.")
            if cysteine_count >= 6:
                concerns.append("High cysteine burden may indicate disulfide-dependent folding that is difficult in a reducing cytoplasm.")
            if not concerns:
                rating = "Recommended for initial soluble-expression screening"
                reasons.append("No major sequence-derived membrane/export/disulfide liability was detected.")
        elif host == "E. coli periplasm":
            if signal or cysteine_count >= 4:
                reasons.append("Periplasmic targeting can be compatible with exported/disulfide-containing bacterial proteins.")
                rating = "Potentially compatible"
        elif host == "Bacillus secretion":
            if signal:
                reasons.append("A secretory protein architecture may be compatible with a secretion-oriented bacterial host.")
            if tm_count > 1:
                concerns.append("Multiple membrane-spanning candidates remain a challenge for soluble secretion.")
    else:
        mammalian = host in {"HEK293/HEK293T", "CHO"}
        insect = host in {"Sf9/Sf21", "High Five"}
        yeast = host in {"S. cerevisiae", "Komagataella/Pichia"}
        if mammalian and (signal or glyco_count or cysteine_count >= 4):
            rating = "Recommended for native-like processing evaluation"
            reasons.append("Mammalian secretory pathways support complex folding, disulfides and many eukaryotic PTMs.")
        elif insect and (signal or glyco_count or cysteine_count >= 4):
            rating = "Potentially compatible"
            reasons.append("Insect cells are often useful for secreted, multidomain and membrane-associated eukaryotic proteins.")
        elif yeast and signal:
            rating = "Potentially compatible with glycosylation caveats"
            reasons.append("Yeast can support secretion and oxidative folding, but glycosylation may differ from mammalian cells.")
        if tm_count >= 2:
            concerns.append("Multiple transmembrane candidates indicate that intact soluble expression is unlikely without membrane support or domain-focused construct design.")
        if low_complexity:
            concerns.append("Low-complexity regions may alter proteolysis, disorder or purification behavior and should be interpreted against functional domains.")

    return {"host": host, "rating": rating, "supporting_reasons": reasons, "concerns": concerns}


def profile_protein_expression(sequence: str, *, domain: str, origin: str, host: str) -> dict[str, Any]:
    """Return conservative, host-aware sequence-derived expressibility evidence."""
    seq = "".join(str(sequence or "").split()).upper().removesuffix("*")
    if "*" in seq:
        raise ValueError("Internal stop symbols: select an uninterrupted protein product; stops are never silently deleted.")
    invalid = sorted(set(seq) - set(HYDROPATHY))
    if not seq:
        raise ValueError("Protein sequence is empty.")
    if invalid:
        raise ValueError(f"Protein profiling requires standard amino acids; unsupported: {', '.join(invalid)}")
    if domain not in {"prokaryotic", "eukaryotic"}:
        raise ValueError("domain must be 'prokaryotic' or 'eukaryotic'.")

    hydrophobic = _hydrophobic_regions(seq)
    signal = _candidate_signal(seq, domain)
    tm = [dict(r, overlaps_signal_candidate=bool(signal and r["start"] <= signal["end"])) for r in hydrophobic]
    lc = _low_complexity_regions(seq)
    ng = _nglyc_sites(seq)
    features = {
        "signal_peptide_candidate": signal,
        "tm_candidates": tm,
        "hydrophobic_regions": hydrophobic,
        "low_complexity_regions": lc,
        "terminal_motifs": _terminal_motifs(seq, "prokaryotic") + _terminal_motifs(seq, "eukaryotic"),
        "functional_motif_candidates": _motifs(seq, "prokaryotic") + [h for h in _motifs(seq, "eukaryotic") if h not in _motifs(seq, "prokaryotic")],
        "n_glycosylation_sequons": ng,
        "cysteine_count": seq.count("C"),
        "cysteine_percent": round(100 * seq.count("C") / len(seq), 2),
        "proline_percent": round(100 * seq.count("P") / len(seq), 2),
        "charged_percent": round(100 * sum(seq.count(x) for x in "DEKR") / len(seq), 2),
    }
    for group in ('tm_candidates','hydrophobic_regions','low_complexity_regions','terminal_motifs','functional_motif_candidates'):
        for hit in features[group]:
            hit['sequence']=seq[hit['start']-1:hit['end']]
            hit['position_class']='N-terminal' if hit['start']<=35 else 'C-terminal' if hit['end']>=len(seq)-9 else 'Internal'
            hit['evidence_kind']='motif_based_prediction'
    if signal: signal['sequence']=seq[:signal['end']]
    assessment = _host_assessment(domain, host, features)

    liabilities: list[dict[str, str]] = []
    if tm:
        liabilities.append({"feature": "Membrane association", "level": "High" if len(tm) > 1 else "Moderate", "reason": f"{len(tm)} hydrophobic transmembrane-like region(s) detected by a simple sequence screen."})
    if signal:
        liabilities.append({"feature": "Native export/localization", "level": "Moderate", "reason": "N-terminal signal/signal-anchor candidate detected; mature-protein boundaries may matter."})
    if seq.count("C") >= 6:
        liabilities.append({"feature": "Disulfide/folding dependence", "level": "Moderate", "reason": "High cysteine content warrants disulfide and host-compartment evaluation."})
    if lc:
        liabilities.append({"feature": "Low complexity / disorder susceptibility", "level": "Moderate", "reason": f"{len(lc)} low-complexity region(s) detected; these may be functional and should not be removed without domain evidence."})
    if domain == "eukaryotic" and ng:
        liabilities.append({"feature": "Glycosylation dependence", "level": "Context-dependent", "reason": f"{len(ng)} N-X-S/T sequon(s) detected; sequons are not proof of glycosylation."})
    if not liabilities:
        liabilities.append({"feature": "Major sequence-derived liabilities", "level": "Low in this screen", "reason": "No major membrane/export/high-cysteine/low-complexity flag was detected. Experimental solubility is still host- and condition-dependent."})

    return {
        "sequence":seq,
        "sequence_identity_note":"One terminal stop may be removed; all residue coordinates refer to the unchanged protein.",
        "domain": domain,
        "origin": origin,
        "host_assessment": assessment,
        "features": features,
        "liabilities": liabilities,
        "interpretation": "Sequence-derived expressibility profile; not a probability of soluble expression or shelf life.",
        "external_validation": external_tool_catalog(domain, origin),
    }


def external_tool_catalog(domain: str, origin: str) -> list[dict[str, str]]:
    common = [
        {"purpose": "Conserved domains", "tool": "NCBI CDD/CD-Search", "evidence": "PSSM/RPS-BLAST domain and conserved-site evidence", "integration": "Optional external query/adapter"},
        {"purpose": "Protein families/domains", "tool": "Pfam + HMMER", "evidence": "Profile-HMM family/domain evidence", "integration": "Optional local/service adapter; do not bundle databases"},
        {"purpose": "Integrated annotation", "tool": "InterPro / InterProScan", "evidence": "Integrated member-database signatures", "integration": "Optional service/local adapter"},
        {"purpose": "Curated function/features", "tool": "UniProt", "evidence": "Curated/automatic sequence feature annotations", "integration": "Optional accession/sequence-match lookup"},
        {"purpose": "Functional motifs/sites", "tool": "PROSITE", "evidence": "Patterns and profiles", "integration": "Optional adapter; review licensing before bundling"},
        {"purpose": "Signal peptide", "tool": "SignalP 6.0", "evidence": "Organism-aware SP type/cleavage prediction", "integration": "Optional licensed/local/service adapter"},
        {"purpose": "Signal peptide vs TM", "tool": "Phobius", "evidence": "Joint signal-peptide/TM topology prediction", "integration": "Optional adapter"},
        {"purpose": "Transmembrane topology", "tool": "DeepTMHMM", "evidence": "Alpha-helical/beta-barrel membrane topology", "integration": "Optional service/local adapter"},
        {"purpose": "Disorder", "tool": "IUPred3 / MobiDBLite", "evidence": "Intrinsic-disorder prediction", "integration": "Optional adapter"},
        {"purpose": "Secondary structure/accessibility", "tool": "NetSurfP-3.0", "evidence": "Secondary structure, accessibility and disorder", "integration": "Optional service adapter"},
        {"purpose": "Sequence solubility", "tool": "Protein-Sol", "evidence": "Sequence-derived solubility propensity; E. coli-oriented training context", "integration": "Optional adapter; contextual interpretation only"},
        {"purpose": "Structure-based aggregation", "tool": "AGGRESCAN3D", "evidence": "Aggregation propensity in structural context", "integration": "Optional structure-dependent adapter"},
        {"purpose": "Structural homology", "tool": "Foldseek", "evidence": "Fast protein-structure similarity search", "integration": "Advanced optional adapter"},
    ]
    if domain == "prokaryotic":
        common.append({"purpose": "Subcellular localization", "tool": "PSORTb", "evidence": "Bacterial/archaeal localization evidence", "integration": "Optional adapter"})
        if origin == "Bacteriophage":
            common.extend([
                {"purpose": "Phage remote homology", "tool": "PHROGs", "evidence": "Phage protein family/profile evidence", "integration": "Optional external/local database adapter; no bundled database"},
                {"purpose": "Remote homology", "tool": "HHpred", "evidence": "Profile-profile HMM comparison including phage/structural databases", "integration": "Optional external adapter"},
            ])
    else:
        common.extend([
            {"purpose": "Subcellular localization", "tool": "DeepLoc", "evidence": "Eukaryotic localization prediction", "integration": "Optional service adapter"},
            {"purpose": "Short linear motifs/degrons", "tool": "ELM", "evidence": "Curated eukaryotic linear motif evidence", "integration": "Optional external lookup with context filtering"},
            {"purpose": "N-glycosylation", "tool": "NetNGlyc", "evidence": "N-glycosylation prediction in supported scope", "integration": "Optional host-scoped adapter"},
        ])
    return common


def protein_profiling_references() -> list[dict[str, str]]:
    return [
        {"label": "SignalP 6.0 — Nature Biotechnology (2022)", "url": "https://www.nature.com/articles/s41587-021-01156-3"},
        {"label": "Foldseek — Nature Biotechnology (2023)", "url": "https://www.nature.com/articles/s41587-023-01773-0"},
        {"label": "NCBI Conserved Domain Database", "url": "https://www.ncbi.nlm.nih.gov/Structure/cdd/cdd.shtml"},
        {"label": "InterPro", "url": "https://www.ebi.ac.uk/interpro/"},
        {"label": "HMMER", "url": "https://hmmer.org/"},
        {"label": "UniProt sequence annotation", "url": "https://www.uniprot.org/help/sequence_annotation"},
        {"label": "IUPred3", "url": "https://academic.oup.com/nar/article/49/W1/W297/6287841"},
        {"label": "NetSurfP-3.0", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC9252760/"},
        {"label": "Protein-Sol", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC5870856/"},
        {"label": "AGGRESCAN3D", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4489226/"},
    ]


# -- what this module can say about its own method --------------------------
#
# The hydropathy table is the Kyte-Doolittle scale, which the module used
# without naming it: the references it carried pointed at the tools it
# deliberately does not reproduce, not at the scale it does use.
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "Candidate hydrophobic segments were found from the hydropathy "
                "profile."
            ),
            method=(
                "Mean Kyte-Doolittle hydropathy over a 19-residue window, "
                "reporting windows at or above 1.6"
            ),
            source_id="kyte_doolittle_1982",
            limitations=(
                "A hydrophobic window is a candidate, not a transmembrane "
                "helix and not a signal peptide. This module does not "
                "reproduce SignalP, DeepTMHMM, InterPro, Pfam, CDD or UniProt, "
                "and a segment found here needs one of those to become a call."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MOTIF_PREDICTION,
            statement="Short sequence motifs were matched as candidates.",
            method="Regular-expression screen for a small set of published motif patterns",
            limitations=(
                "A pattern match is a candidate, never a domain call. Short "
                "motifs occur by chance, and function depends on context and "
                "accessibility that sequence alone does not establish."
            ),
        ),
    ),
    source_ids=("kyte_doolittle_1982",),
)
