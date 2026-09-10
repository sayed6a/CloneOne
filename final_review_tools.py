from __future__ import annotations

from collections.abc import Iterable

from Bio.Seq import Seq

from visualization import _centered_stroke_box

from cloning_tools import ConstructResult
from feature_tools import remap_features_for_replacement

DNA_BASES = set("ATGC")
FRAME_LABELS = ("+1", "+2", "+3", "-1", "-2", "-3")


def normalize_strict_dna(text: str) -> str:
    """Normalize whitespace only; reject every non-ATGC character."""
    seq = "".join((text or "").split()).upper()
    invalid = sorted(set(seq) - DNA_BASES)
    if invalid:
        raise ValueError(
            "Invalid base(s): " + ", ".join(repr(x) for x in invalid[:20]) +
            ". Final-review editing accepts A, T, G and C only."
        )
    if not seq:
        raise ValueError("Sequence is empty.")
    return seq


def six_frame_translations(sequence: str) -> dict[str, str]:
    seq = normalize_strict_dna(sequence)
    rc = str(Seq(seq).reverse_complement())
    out: dict[str, str] = {}
    for frame in range(3):
        f = seq[frame:]
        f = f[: len(f) - (len(f) % 3)]
        out[f"+{frame + 1}"] = str(Seq(f).translate()) if f else ""
        r = rc[frame:]
        r = r[: len(r) - (len(r) % 3)]
        out[f"-{frame + 1}"] = str(Seq(r).translate()) if r else ""
    return out


def frame_sequence(sequence: str, frame_label: str) -> tuple[str, int, int]:
    """Return oriented DNA, frame offset, and strand for a six-frame label."""
    seq = normalize_strict_dna(sequence)
    if frame_label not in FRAME_LABELS:
        raise ValueError(f"Unknown translation frame: {frame_label}")
    strand = 1 if frame_label.startswith("+") else -1
    frame = int(frame_label[1:]) - 1
    oriented = seq if strand == 1 else str(Seq(seq).reverse_complement())
    return oriented, frame, strand


def codon_protein_rows(sequence: str, frame_label: str = "+1", start_nt: int = 0, window_nt: int = 180):
    """Return codon/amino-acid rows for a moving review window."""
    oriented, frame, strand = frame_sequence(sequence, frame_label)
    start = max(frame, int(start_nt))
    # Snap to the selected reading frame.
    start = frame + ((start - frame) // 3) * 3
    end = min(len(oriented), start + max(3, int(window_nt)))
    end -= (end - start) % 3
    codons = [oriented[i:i + 3] for i in range(start, end, 3)]
    aas = [str(Seq(c).translate()) for c in codons]
    return {
        "frame": frame_label,
        "strand": strand,
        "start": start,
        "end": end,
        "codons": codons,
        "amino_acids": aas,
    }


def construct_from_record(record: dict, sequence: str | None = None) -> ConstructResult:
    seq = (sequence or record.get("sequence") or "").upper()
    if not seq:
        return ConstructResult(False, "No sequence was loaded.")
    features = list(record.get("features") or [])
    topology = str(record.get("topology") or "linear").lower()
    return ConstructResult(
        True,
        "Sequence loaded for final annotation and review.",
        sequence=seq,
        insert_segment="",
        left_junction=None,
        right_junction=None,
        notes=[],
        features=features,
        metadata={
            "review_source": "uploaded",
            "source_filename": record.get("source_filename", ""),
            "source_format": record.get("format", "sequence"),
            "source_name": record.get("name", "sequence"),
            "source_record_id": record.get("record_id", ""),
            "source_record_name": record.get("record_name", ""),
            "source_description": record.get("description", ""),
            "source_annotations": dict(record.get("annotations") or {}),
            "source_dbxrefs": list(record.get("dbxrefs") or []),
            "topology": topology,
            "source_annotation_count": len(features),
        },
    )



def apply_review_edit(cr: ConstructResult, start: int, end: int, replacement: str) -> ConstructResult:
    replacement = normalize_strict_dna(replacement) if replacement else ""
    start=max(0,int(start)); end=max(start,int(end))
    seq=cr.sequence[:start]+replacement+cr.sequence[end:]
    delta=len(replacement)-(end-start)
    lj,rj=cr.left_junction,cr.right_junction
    if lj is not None and rj is not None:
        if end <= lj:
            lj += delta; rj += delta
        elif start >= rj:
            pass
        else:
            if start < lj:
                lj=max(start,lj+delta)
            rj=max(lj,rj+delta)
    features=remap_features_for_replacement(cr.features or [],start,end,len(replacement))
    insert_segment=cr.insert_segment or ""
    if lj is not None and rj is not None and 0 <= lj <= rj <= len(seq):
        insert_segment=seq[lj:rj]
    return ConstructResult(
        True,"Final-review DNA edited.",seq,insert_segment,lj,rj,
        list(cr.notes or [])+[f"Edited {start+1}-{end}"],features,dict(cr.metadata or {}),
    )

def feature_identity(feature: dict) -> tuple:
    return (
        str(feature.get("type", "")),
        int(feature.get("start", 0) or 0),
        int(feature.get("end", 0) or 0),
        int(feature.get("strand", 0) or 0),
        str(feature.get("label", "")),
    )


def merge_features(*feature_sets: Iterable[dict]) -> list[dict]:
    out: list[dict] = []
    seen = set()
    for features in feature_sets:
        for feature in features or []:
            key = feature_identity(feature)
            if key in seen:
                continue
            seen.add(key)
            out.append(dict(feature))
    return out



def suggested_gene_name(record: dict | None) -> str:
    """Return the best metadata-derived gene/GOI name from an uploaded record.

    Annotated gene/CDS labels are preferred.  A meaningful FASTA/record name is
    used only when no feature-level gene metadata is available. Generic parser
    placeholders are ignored so the UI can require a user-supplied name.
    """
    if not record:
        return ""
    from cloneone.services.sequence_io import sequence_metadata
    metadata=sequence_metadata(record)
    if metadata["gene_name"]:
        return metadata["gene_name"]
    generic={"", "sequence", "record", "unknown", "<unknown>", ".", "pasted_sequence"}
    named_features = [f for f in record.get("features") or []
                      if str(f.get("type", "")).lower() in {"cds", "gene", "misc_feature"}]
    for feature in named_features if len(named_features) == 1 else []:
        if str(feature.get("type","")).lower() not in {"cds","gene","misc_feature"}:
            continue
        qualifiers=feature.get("qualifiers") or {}
        for key in ("gene","label","name","locus_tag","product"):
            values=qualifiers.get(key) or []
            if not isinstance(values,(list,tuple)):
                values=[values]
            for value in values:
                text=str(value or "").strip()
                if text and text.lower() not in generic:
                    return text
        label=str(feature.get("label") or "").strip()
        if label and label.lower() not in generic:
            return label
    name=str(record.get("name") or "").strip()
    if name and name.lower() not in generic and not name.lower().startswith("unnamed"):
        return name
    return ""


def goi_annotation_feature(cr: ConstructResult, name: str) -> dict | None:
    """Build the default GOI feature from CloneOne's known ligation boundaries."""
    if cr.left_junction is None or cr.right_junction is None:
        return None
    start=int(cr.left_junction); end=int(cr.right_junction)
    if not (0 <= start < end <= len(cr.sequence)):
        return None
    label=(name or "GOI").strip() or "GOI"
    return {
        "type":"CDS", "start":start, "end":end, "strand":1, "label":label,
        "parts":[{"start":start,"end":end,"strand":1}],
        "qualifiers":{
            "gene":[label],
            "note":["GOI region derived from CloneOne ligation boundaries; verify the feature name and reading frame before final use."],
        },
    }


def metadata_auto_annotations(cr: ConstructResult, goi_name: str = "") -> list[dict]:
    """Return source annotations plus a named GOI feature when junctions are known."""
    features=list(cr.features or [])
    goi=goi_annotation_feature(cr,goi_name or str((cr.metadata or {}).get("goi_name") or "GOI"))
    if goi is not None:
        # Avoid duplicate insertion-region annotations from repeated clicks.
        same_region=lambda f: int(f.get("start",-1))==goi["start"] and int(f.get("end",-1))==goi["end"]
        if not any(same_region(f) and str(f.get("label","")).lower()==goi["label"].lower() for f in features):
            features=merge_features(features,[goi])
    return features


def annotated_plasmid_svg(
    sequence_length: int,
    features: list[dict] | None,
    title: str = "Final cloned vector",
) -> str:
    """Compatibility entry point for CloneOne's canonical plasmid renderer."""
    from visualization import plasmid_svg

    return plasmid_svg(
        sequence_length,
        features=features,
        title=title,
        size=620,
        width=760,
        height=620,
    )


def annotated_plasmid_raster(
    sequence_length: int,
    features: list[dict] | None,
    title: str,
    fmt: str = "PNG",
    dpi: int = 300,
) -> bytes:
    """Compatibility entry point for CloneOne's canonical plasmid renderer."""
    from visualization import plasmid_raster

    return plasmid_raster(
        sequence_length,
        features=features,
        title=title,
        width=760,
        height=620,
        dpi=dpi,
        fmt=fmt,
    )


def annotated_plasmid_pdf(
    sequence_length: int,
    features: list[dict] | None,
    title: str,
) -> bytes:
    """Compatibility entry point for CloneOne's canonical plasmid renderer."""
    from visualization import plasmid_pdf

    return plasmid_pdf(
        sequence_length,
        features=features,
        title=title,
        width=760,
        height=620,
    )
