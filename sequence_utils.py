from __future__ import annotations
import gzip, io, re, struct
from pathlib import Path
from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation

from snapgene_probe import (
    validate_signature as _probe_validate_signature,
    scan_snapgene_packets as _probe_scan_snapgene_packets,
    extract_with_sgffp as _probe_extract_with_sgffp,
    extract_uncompressed_block0 as _probe_extract_uncompressed_block0,
)

from cloneone import __version__

IUPAC_DNA=set("ACGTRYSWKMBDHVN")

SEQUENCE_UPLOAD_EXTENSIONS = [
    "fasta", "fa", "fas", "fna", "ffn", "frn",
    "txt", "seq", "gb", "gbk", "gbff", "genbank", "ape", "embl", "dna",
    "faa", "aa", "pep", "prot", "protein", "gp", "gpt",
]

def clean_sequence(text):
    if not text:return ""
    lines=[]
    for line in text.strip().splitlines():
        line=line.strip()
        if not line or line.startswith(">"):continue
        lines.append(line)
    return re.sub(r"[^A-Za-z]","","".join(lines)).upper()

def validate_dna(seq):
    if not seq:return False,"Sequence is empty."
    bad=sorted(set(seq)-IUPAC_DNA)
    return (False,f"Unsupported DNA character(s): {', '.join(bad)}") if bad else (True,"")

def reverse_complement(seq):
    return str(Seq(seq).reverse_complement())

def gc_percent(seq):
    """GC over the whole length, ambiguous bases in the denominator.

    This is the convention ``cloneone.services.sequence_composition``
    documents and the desktop application reports, so a sequence gives the
    same number in both. It used to divide by the unambiguous bases only,
    which made GGGGNNNN read as 100% here and 50% there -- two defensible
    conventions carried in one product without saying which was which.

    On a sequence that is part N this is a lower bound on the GC, not the
    GC of the part that happens to be known. Report the ambiguous count
    beside it where there is room, as ``composition`` does, so the number
    can be read for what it is.

    Cleaning matches the services exactly: whitespace out, upper case, U
    counted as T. Nothing is dropped from the denominator, because a
    sequence that changes length under cleaning moves every number
    counted from it.
    """
    text="".join(str(seq or "").split()).upper().replace("U","T")
    return 0.0 if not text else 100.0*(text.count("G")+text.count("C"))/len(text)

def translate(seq,frame=0):
    seq=seq.upper()[frame:]
    seq=seq[:len(seq)-(len(seq)%3)]
    return "" if not seq else str(Seq(seq).translate())

def find_motif(seq,motif,circular=False):
    seq,motif=seq.upper(),motif.upper()
    if not seq or not motif:return []
    search=seq+(seq[:len(motif)-1] if circular and len(motif)>1 else "")
    out=[];p=0
    while True:
        i=search.find(motif,p)
        if i<0:break
        if i<len(seq):out.append(i)
        p=i+1
    return out




def _native_snapgene_offset(raw: bytes) -> int | None:
    """Return the start offset of a verified SnapGene cookie packet.

    Native SnapGene normally starts at byte 0 with packet type 0x09 and a
    14-byte cookie payload beginning ``SnapGene``.  Some mail/text handling
    programs can prepend only a UTF-8 BOM or whitespace when a binary file is
    renamed ``.txt``.  We tolerate only that harmless prefix; arbitrary bytes
    before the cookie are never skipped.
    """
    if not raw:
        return None
    signature=b"\x09\x00\x00\x00\x0eSnapGene"
    candidates=[]
    if raw.startswith(signature):
        candidates.append(0)
    pos=raw.find(signature,1,64)
    if pos>=0:
        candidates.append(pos)
    for pos in candidates:
        prefix=raw[:pos]
        if prefix and prefix not in {b"\xef\xbb\xbf", b"\n", b"\r\n", b" ", b"\t"}:
            # Only tolerate BOM/ASCII whitespace combinations.
            cleaned=prefix.replace(b"\xef\xbb\xbf",b"").strip(b" \t\r\n")
            if cleaned:
                continue
        candidate=raw[pos:]
        try:
            _probe_validate_signature(candidate)
        except Exception:  # nosec B112 - try the next candidate signature
            continue
        return pos
    return None


def _has_native_snapgene_cookie(raw: bytes) -> bool:
    """Content-based SnapGene detection, independent of filename extension."""
    return _native_snapgene_offset(raw) is not None


def _snapgene_text_marker(text: str) -> str | None:
    """Identify text that explicitly claims SnapGene/Snap provenance.

    This is a *routing hint*, never proof that arbitrary surrounding letters are
    DNA.  ``SnapGene`` is high-confidence; standalone ``snap`` is accepted only
    as a word and is still handled defensively.
    """
    head=(text or "")[:65536]
    if re.search(r"(?i)\bsnapgene\b",head):
        return "SnapGene"
    if re.search(r"(?i)\bsnap\b",head):
        return "Snap"
    return None


def _parse_snapgene_text_export(text: str, name: str):
    """Parse only explicit sequence fields from SnapGene-labelled text.

    We intentionally do not scan all prose/XML/cache text for IUPAC letters.
    Supported textual representations are FASTA, GenBank, and an explicit
    ``<Sequence>...</Sequence>`` or ``Sequence: ...`` field.
    """
    stripped=(text or "").lstrip("\ufeff \t\r\n")
    if stripped.startswith(">"):
        records=list(SeqIO.parse(io.StringIO(stripped),"fasta"))
        if records:
            return records,"FASTA/SnapGene text"
    upper=stripped.upper()
    if upper.startswith("LOCUS") and "ORIGIN" in upper:
        records=list(SeqIO.parse(io.StringIO(stripped),"genbank"))
        if records:
            return records,"GenBank/SnapGene text"

    m=re.search(r"(?is)<Sequence(?:\s+[^>]*)?>(.*?)</Sequence>",stripped)
    if m:
        seq=re.sub(r"[^A-Za-z]","",m.group(1)).upper()
        ok,msg=validate_dna(seq)
        if ok:
            rec=SeqRecord(Seq(seq),id=Path(name).stem,name=Path(name).stem,description="SnapGene-labelled text sequence")
            rec.annotations["molecule_type"]="DNA"
            rec.annotations["topology"]="linear"
            return [rec],"SnapGene text"

    # Explicit single/multiline Sequence: field. Stop at the next labelled field.
    m=re.search(r"(?ims)^\s*sequence\s*[:=]\s*([A-Za-z0-9\s.-]+?)(?=^\s*[A-Za-z][A-Za-z _-]{1,40}\s*[:=]|\Z)",stripped)
    if m:
        seq=re.sub(r"[^A-Za-z]","",m.group(1)).upper()
        ok,msg=validate_dna(seq)
        if ok:
            rec=SeqRecord(Seq(seq),id=Path(name).stem,name=Path(name).stem,description="SnapGene-labelled text sequence")
            rec.annotations["molecule_type"]="DNA"
            rec.annotations["topology"]="linear"
            return [rec],"SnapGene text"
    return [],None


def _looks_like_binary_data(raw: bytes) -> bool:
    """Conservatively identify non-text bytes before plain-text parsing.

    This prevents arbitrary binary metadata from being decoded with replacement
    characters and then mined for IUPAC-looking letter runs.  Native SnapGene
    content is detected separately before this guard.
    """
    if not raw:
        return False
    sample=raw[:8192]
    if b"\x00" in sample:
        return True
    controls=sum(1 for b in sample if b < 9 or 13 < b < 32 or b == 127)
    return controls > max(2, len(sample)//100)


def _parse_plain_text_dna_safely(text: str):
    """Extract sequence-like lines/tokens without turning prose into DNA.

    Whitespace, digits and punctuation are harmless.  If alphabetic non-DNA
    text is present, only tokens composed entirely of IUPAC DNA symbols are
    retained.  This avoids the old failure mode where words such as metadata
    labels were stripped down to A/C/G/T-looking letters and appended to the
    sequence.
    """
    pieces=[]
    ignored_text=False
    for raw_line in (text or "").splitlines():
        line=raw_line.strip()
        if not line or line.startswith(">"):
            continue
        letters=re.sub(r"[^A-Za-z]","",line).upper()
        if not letters:
            continue
        if set(letters)<=IUPAC_DNA:
            pieces.append(letters)
            continue
        ignored_text=True
        tokens=re.findall(r"[A-Za-z]+",line)
        good=[tok.upper() for tok in tokens if len(tok)>=4 and set(tok.upper())<=IUPAC_DNA]
        if good:
            pieces.extend(good)
    seq="".join(pieces)
    return seq,ignored_text

def _as_text(value):
    if value is None:
        return ""
    if isinstance(value,(list,tuple)):
        return "; ".join(str(v) for v in value if v is not None)
    return str(value)


def _meaningful_record_name(rec, fallback):
    unknown={"", "<unknown id>", "<unknown name>", "unknown", "."}
    for candidate in (getattr(rec,"name",None), getattr(rec,"id",None)):
        value=(candidate or "").strip()
        if value.lower() not in unknown:
            return value
    return Path(fallback).stem or "sequence"


def _record_features(rec):
    """Normalize annotated features while preserving GenBank/SnapGene semantics.

    Biopython already interprets ``complement()``, ``join()`` and circular
    feature locations.  CloneOne keeps those ordered parts and their strand
    instead of reducing every feature to a single start/end pair.  Qualifiers
    are retained as text lists so labels and source metadata survive round trips.
    """
    features=[]
    for f in getattr(rec, "features", []) or []:
        qualifiers={}
        for key,value in (getattr(f,"qualifiers",{}) or {}).items():
            values=value if isinstance(value,(list,tuple)) else [value]
            qualifiers[str(key)]=[str(v) for v in values if v is not None]

        label=""
        for key in (
            "label","gene","locus_tag","name","product","bound_moiety",
            "regulatory_class","mobile_element_type","note",
        ):
            vals=qualifiers.get(key) or []
            if vals and str(vals[0]).strip():
                label=str(vals[0]).strip()
                break
        if not label and str(getattr(f,"type","")).lower()=="source":
            for key in ("organism","strain","plasmid"):
                vals=qualifiers.get(key) or []
                if vals and str(vals[0]).strip():
                    label=str(vals[0]).strip()
                    break

        location=getattr(f,"location",None)
        if location is None:
            continue
        raw_parts=list(getattr(location,"parts",None) or [location])
        parts=[]
        for part in raw_parts:
            parts.append({
                "start":int(part.start),
                "start_fuzzy":type(part.start).__name__ if type(part.start).__name__ != "ExactPosition" else "",
                "end_fuzzy":type(part.end).__name__ if type(part.end).__name__ != "ExactPosition" else "",
                "end":int(part.end),
                "strand":getattr(part,"strand",None),
                "ref":getattr(part,"ref",None),
                "ref_db":getattr(part,"ref_db",None),
                "location":str(part),
            })

        strand=getattr(location,"strand",None)
        if strand not in (-1,1):
            strands={x.get("strand") for x in parts if x.get("strand") in (-1,1)}
            strand=next(iter(strands)) if len(strands)==1 else None

        operator=getattr(location,"operator",None)
        starts=[x["start"] for x in parts]
        ends=[x["end"] for x in parts]
        features.append({
            "type":str(getattr(f,"type","") or "misc_feature"),
            "start":min(starts) if starts else int(location.start),
            "end":max(ends) if ends else int(location.end),
            "strand":strand,
            "label":label,
            "parts":parts,
            "qualifiers":qualifiers,
            "location":str(location),
            "operator":operator,
            "is_compound":len(parts)>1,
        })
    return features



def _iter_snapgene_packets(raw: bytes):
    """Yield native SnapGene TLV packets without decoding metadata as DNA.

    SnapGene ``.dna`` files are binary containers.  Each packet is one type
    byte, a 4-byte big-endian payload length, then that payload.  Only packet
    type ``0x00`` contains the nucleotide sequence; feature/notes/primer packets
    may contain arbitrary text and must never be passed through ``clean_sequence``.
    """
    pos=0
    total=len(raw)
    while pos < total:
        if total-pos < 5:
            raise ValueError(f"Truncated SnapGene packet header at byte {pos}.")
        packet_type=raw[pos]
        length=struct.unpack(">I",raw[pos+1:pos+5])[0]
        start=pos+5
        end=start+length
        if end > total:
            raise ValueError(
                f"Truncated SnapGene packet 0x{packet_type:02X}: "
                f"declares {length} bytes but file ends early."
            )
        yield packet_type, raw[start:end]
        pos=end


def _parse_snapgene_native(raw: bytes):
    """Extract an uncompressed native SnapGene DNA packet defensively.

    The cookie and DNA packet are authoritative.  Trailing cache/annotation
    irregularities are reported separately and never interpreted as sequence.
    """
    _probe_validate_signature(raw)
    packets,container_warning=_probe_scan_snapgene_packets(raw)
    block0=_probe_extract_uncompressed_block0(packets)
    if block0 is None:
        raise ValueError("No uncompressed SnapGene DNA block 0 was found.")
    return {
        "sequence":block0["sequence"],
        "topology":block0["topology"],
        "packet_count":len(packets),
        "packet_types":[p["type"] for p in packets],
        "dna_packet_length":len(block0["sequence"]),
        "container_warning":container_warning,
    }

def _sgff_feature_to_seqfeature(feature, sequence_length: int, topology: str):
    """Convert the stable sgffp feature surface into a Biopython feature."""
    try:
        start=int(getattr(feature,"start"))
        end=int(getattr(feature,"end"))
    except Exception:
        return None
    strand_value=getattr(feature,"strand","+")
    strand=-1 if str(strand_value).strip() in {"-","-1","2"} else 1
    start=max(0,min(sequence_length,start))
    end=max(0,min(sequence_length,end))
    if topology=="circular" and start>end:
        location=FeatureLocation(start,sequence_length,strand=strand)+FeatureLocation(0,end,strand=strand)
    else:
        lo,hi=sorted((start,end))
        if lo==hi:
            return None
        location=FeatureLocation(lo,hi,strand=strand)
    name=str(getattr(feature,"name","") or "").strip()
    feature_type=str(getattr(feature,"type","misc_feature") or "misc_feature")
    qualifiers={}
    if name:
        qualifiers["label"]=[name]
    extras=getattr(feature,"extras",None)
    if isinstance(extras,dict):
        for key,value in extras.items():
            if key not in qualifiers and value not in (None,""):
                qualifiers[str(key)]=value if isinstance(value,list) else [value]
    return SeqFeature(location=location,type=feature_type,qualifiers=qualifiers)


def _parse_snapgene_with_sgffp(raw: bytes, fallback_name: str):
    """Read modern SnapGene files, including compressed DNA block type 1."""
    try:
        from sgffp import SgffReader
    except ImportError:
        return None,"sgffp is not installed"
    try:
        sgff=SgffReader.from_bytes(raw)
        seq_model=sgff.sequence
        sequence=str(seq_model.value).upper()
        ok,msg=validate_dna(sequence)
        if not ok:
            raise ValueError(msg)
        topology=str(getattr(seq_model,"topology","linear") or "linear").lower()
        if topology not in {"linear","circular"}:
            topology="linear"
        rec=SeqRecord(
            Seq(sequence),
            id=Path(fallback_name).stem,
            name=Path(fallback_name).stem,
            description="",
        )
        rec.annotations["molecule_type"]="DNA"
        rec.annotations["topology"]=topology
        # Metadata is read section by section so one unreadable section cannot discard
        # the rest. Anything lost is recorded; annotations are evidence, not decoration.
        annotation_warnings=[]
        try:
            if getattr(sgff,"has_notes",False):
                notes=sgff.notes
                description=str(getattr(notes,"description","") or "").strip()
                if description:
                    rec.description=description
        except Exception as exc:
            annotation_warnings.append(f"SnapGene notes could not be read ({type(exc).__name__}: {exc}); the record description was left empty.")
        try:
            if getattr(sgff,"has_features",False):
                unmapped=0
                for feature in sgff.features:
                    sf=_sgff_feature_to_seqfeature(feature,len(sequence),topology)
                    if sf is not None:
                        rec.features.append(sf)
                    else:
                        unmapped+=1
                if unmapped:
                    annotation_warnings.append(f"{unmapped} SnapGene feature(s) had coordinates that could not be mapped and were not imported.")
        except Exception as exc:
            annotation_warnings.append(f"The SnapGene feature table could not be read ({type(exc).__name__}: {exc}); {len(rec.features)} feature(s) were imported before it failed.")
        return (rec,{
            "sequence":sequence,
            "topology":topology,
            "packet_types":list(getattr(sgff,"types",[]) or []),
            "packet_count":sum(len(v) if isinstance(v,list) else 1 for v in getattr(sgff,"blocks",{}).values()),
            "dna_packet_length":len(sequence),
            "parser":"sgffp",
            "annotation_warnings":annotation_warnings,
        }),""
    except Exception as exc:
        return None,f"sgffp parser error: {exc}"


def _repaired_snapgene_metadata_record(raw: bytes, packets, fallback_name: str):
    """Parse recoverable annotations from a minimal, structurally valid stream.

    Auto-generated/cache blocks are intentionally omitted.  Only the cookie,
    explicit block-0 DNA and annotation packets understood by Biopython are kept.
    The resulting record is used for metadata only; its sequence is overwritten
    by the independently recovered authoritative sequence before returning.
    """
    keep_types={0x09,0x00,0x05,0x06,0x0A}
    selected=[p for p in packets if p.get("type") in keep_types]
    if not any(p.get("type")==0x09 for p in selected):
        return None
    if not any(p.get("type")==0x00 for p in selected):
        return None
    repaired=b"".join(raw[p["header_start"]:p["payload_end"]] for p in selected)
    try:
        return SeqIO.read(io.BytesIO(repaired),"snapgene")
    except Exception:
        return None


def _parse_snapgene_upload(raw: bytes, fallback_name: str):
    """Parse native SnapGene DNA defensively with sequence/metadata separation.

    1. Verify only the native SnapGene cookie.
    2. Prefer sgffp for the authoritative sequence when it can parse the file.
    3. Fall back to the explicit uncompressed block-0 sequence packet.
    4. Parse annotations independently via Biopython/sgffp/recovered TLV suffixes.

    No whole-file nucleotide-letter scan is used anywhere in this path.

    Broken
    Notes/History/property packets later in the file must never invalidate that
    sequence.
    """
    _probe_validate_signature(raw)
    packets,container_warning=_probe_scan_snapgene_packets(raw)
    packet_types=[p["type"] for p in packets]

    warnings=[]
    if container_warning:
        warnings.append(container_warning)

    authoritative=None
    sgff_sequence_error=""
    try:
        probe=_probe_extract_with_sgffp(raw)
        authoritative={
            "sequence":probe["sequence"],
            "topology":probe["topology"],
            "packet_types":packet_types,
            "packet_count":len(packet_types),
            "dna_packet_length":len(probe["sequence"]),
            "parser":"sgffp",
            "extraction_source":"snapgene_probe",
        }
    except Exception as exc:
        sgff_sequence_error=f"sgffp sequence parser warning: {exc}"
        block0=_probe_extract_uncompressed_block0(packets)
        if block0 is None:
            if 0x01 in packet_types:
                raise ValueError(
                    "This SnapGene file uses compressed DNA storage (block type 1), "
                    "but sgffp could not decode it. Reinstall CloneOne dependencies "
                    "and retry with sgffp>=0.21,<0.23."
                ) from exc
            raise ValueError("No recoverable SnapGene DNA block 0 or 1 was found.") from exc
        authoritative={
            "sequence":block0["sequence"],
            "topology":block0["topology"],
            "packet_types":packet_types,
            "packet_count":len(packet_types),
            "dna_packet_length":len(block0["sequence"]),
            "parser":"native block 0",
            "extraction_source":"snapgene_probe",
        }
        warnings.append(sgff_sequence_error)

    # Parse metadata separately.  sgffp is useful when Biopython cannot handle a
    # modern block, but Biopython's feature model is preferred when the original
    # or repaired container is readable.
    sgff_result,sgff_error=_parse_snapgene_with_sgffp(raw,fallback_name)
    sgff_rec=sgff_result[0] if sgff_result is not None else None
    sgff_annotation_warnings=list(sgff_result[1].get("annotation_warnings") or []) if sgff_result is not None else []

    try:
        rec=SeqIO.read(io.BytesIO(raw),"snapgene")
    except Exception as bio_exc:
        repaired=_repaired_snapgene_metadata_record(raw,packets,fallback_name)
        if repaired is not None:
            rec=repaired
            warnings.append(
                f"Biopython full-container parser warning: {bio_exc}; "
                "sequence was recovered independently and valid feature/primer/notes "
                "packets were parsed from a repaired metadata-only stream."
            )
        elif sgff_rec is not None:
            rec=sgff_rec
            warnings.append(
                f"Biopython annotation parser warning: {bio_exc}; "
                "sgffp annotations were used where available."
            )
            # These annotations are the ones actually imported, so say what they lost.
            warnings.extend(sgff_annotation_warnings)
        else:
            rec=SeqRecord(
                Seq(authoritative["sequence"]),
                id=Path(fallback_name).stem,
                name=Path(fallback_name).stem,
                description="SnapGene DNA sequence; annotations could not be decoded",
            )
            rec.annotations["molecule_type"]="DNA"
            rec.annotations["topology"]=authoritative["topology"]
            warnings.append(
                f"Biopython annotation parser warning: {bio_exc}; "
                "the DNA sequence is valid but some/all SnapGene metadata could not be recovered."
            )
            if sgff_error:
                warnings.append(sgff_error)
    else:
        # A successful full Biopython parse means no additional annotation warning
        # is needed.  A prior sgffp *sequence* fallback warning is still retained.
        pass

    # Enforce the authoritative molecule after metadata parsing so annotations can
    # never replace or contaminate DNA.
    rec.seq=Seq(authoritative["sequence"])
    rec.annotations["molecule_type"]="DNA"
    rec.annotations["topology"]=authoritative["topology"]
    return rec,authoritative,"; ".join(dict.fromkeys(w for w in warnings if w))

def parse_sequence_upload(uploaded_file):
    """Parse common molecular-sequence uploads into annotation-aware records.

    FASTA/plain-text inputs provide sequence only. GenBank/NCBI, GenPept
    ``.gp/.gpt``, EMBL and SnapGene ``.dna`` inputs retain record metadata,
    topology and annotated features whenever Biopython exposes them. Compound
    and circular feature locations are retained as ordered parts so feature
    extraction remains correct across the origin.
    """
    if uploaded_file is None:
        return []
    raw=uploaded_file.getvalue()
    name=getattr(uploaded_file,"name","sequence") or "sequence"
    ext=name.rsplit(".",1)[-1].lower() if "." in name else "txt"

    def pack(rec,fmt):
        annotations=getattr(rec,"annotations",{}) or {}
        topology=annotations.get("topology","linear")
        description=getattr(rec,"description","") or ""
        record_name=_meaningful_record_name(rec,name)
        return {
            "name":record_name,
            "record_id":str(getattr(rec,"id","") or ""),
            "record_name":str(getattr(rec,"name","") or ""),
            "description":description if not description.startswith("<unknown") else "",
            "sequence":str(rec.seq).upper(),
            "features":_record_features(rec),
            "topology":str(topology or "linear").lower(),
            "format":fmt,
            "source_filename":name,
            "dbxrefs":[str(x) for x in (getattr(rec,"dbxrefs",[]) or [])],
            "annotations":{str(k):_as_text(v) for k,v in annotations.items()},
        }

    def pack_snapgene(snap_raw=None):
        snap_raw=raw if snap_raw is None else snap_raw
        rec,native,parser_warning=_parse_snapgene_upload(snap_raw,name)
        packed=pack(rec,"SnapGene DNA")
        # A SnapGene file has no name field, so Biopython uses the first word of
        # the file's comment ("See also GenBank accession ..." -> "See"). The file
        # name is what SnapGene itself shows, so prefer it over that word.
        comment_word=str(packed.get("description") or "").split(" ",1)[0].strip()
        if comment_word and packed.get("name")==comment_word:
            packed["name"]=Path(name).stem or packed["name"]
        packed["snapgene"]={
            "native_binary":True,
            "packet_count":native["packet_count"],
            "packet_types":native["packet_types"],
            "dna_packet_length":native["dna_packet_length"],
            "parser":native.get("parser","SnapGene"),
            "extraction_source":native.get("extraction_source","snapgene_probe"),
            "annotation_warning":parser_warning,
        }
        return packed

    snap_offset=_native_snapgene_offset(raw)
    if snap_offset is not None:
        snap_raw=raw[snap_offset:]
        packed=pack_snapgene(snap_raw)
        if ext!="dna" or snap_offset:
            prefix_note=(
                " A harmless BOM/whitespace prefix was removed before parsing."
                if snap_offset else ""
            )
            packed["parse_warning"]=(
                f"Verified native SnapGene binary content was detected although the filename "
                f"ends with '.{ext}'. CloneOne used the SnapGene molecule packet rather than "
                f"the plain-text parser.{prefix_note} Rename the file back to .dna when possible."
            )
        return [packed]

    if ext=="dna":
        # A .dna extension alone is never enough: fake/plain text renamed .dna
        # must still fail the native-cookie validation.
        return [pack_snapgene()]

    if _looks_like_binary_data(raw):
        raise ValueError(
            "This upload contains binary data, not a supported plain-text DNA sequence. "
            "Use the file's correct format/extension instead of parsing binary bytes as TXT/SEQ."
        )

    text=raw.decode("utf-8",errors="replace")
    marker=_snapgene_text_marker(text) if ext in {"txt","seq"} else None
    if marker:
        snap_text_records,snap_text_format=_parse_snapgene_text_export(text,name)
        if snap_text_records:
            packed_records=[pack(rec,snap_text_format) for rec in snap_text_records]
            for item in packed_records:
                item["parse_warning"]=(
                    f"{marker}-labelled text was detected. CloneOne parsed only an explicit "
                    "sequence field/standard sequence section and ignored other text metadata."
                )
            return packed_records
        raise ValueError(
            f"{marker}-labelled text was detected, but no verified native SnapGene cookie or "
            "explicit FASTA/GenBank/<Sequence>/Sequence: DNA field was found. CloneOne will not "
            "mine arbitrary SnapGene text or metadata for A/T/G/C letters. Export the molecule "
            "from SnapGene as native .dna, GenBank, or FASTA."
        )

    if ext in {"gb","gbk","gbff","genbank","ape"}:
        return [pack(rec,"GenBank") for rec in SeqIO.parse(io.StringIO(text),"genbank")]
    if ext in {"gp", "gpt"}:
        return [pack(rec, "GenPept") for rec in SeqIO.parse(io.StringIO(text), "genbank")]
    if ext=="embl":
        return [pack(rec,"EMBL") for rec in SeqIO.parse(io.StringIO(text),"embl")]
    if ext in {"faa", "aa", "pep", "prot", "protein"}:
        if not text.lstrip().startswith(">"):
            # Some protein tools export a bare one-line sequence.  Let the
            # canonical adapter classify that content instead of asking the
            # FASTA parser to interpret it as a headerless record.
            ext = "txt"
        else:
            records = []
            for rec in SeqIO.parse(io.StringIO(text), "fasta"):
                records.append(pack(rec, "Protein FASTA"))
            return records
    if ext in {"fasta","fa","fas","fna","ffn","frn"}:
        return [pack(rec,"FASTA") for rec in SeqIO.parse(io.StringIO(text),"fasta")]

    # Plain .txt/.seq: parse FASTA when explicit, otherwise use a safe DNA
    # extractor that never converts arbitrary prose/metadata into nucleotides.
    stripped=text.lstrip()
    if stripped.startswith(">"):
        records=list(SeqIO.parse(io.StringIO(text),"fasta"))
        if records:
            return [pack(rec,"FASTA/text") for rec in records]
    if stripped.upper().startswith("LOCUS") and "ORIGIN" in stripped.upper():
        records=list(SeqIO.parse(io.StringIO(text),"genbank"))
        if records:
            return [pack(rec,"GenBank/text") for rec in records]
    seq,ignored_text=_parse_plain_text_dna_safely(text)
    if not seq:
        return []
    rec=SeqRecord(Seq(seq),id=Path(name).stem,name=Path(name).stem,description="Plain-text DNA sequence")
    rec.annotations["molecule_type"]="DNA"
    rec.annotations["topology"]="linear"
    packed=pack(rec,"Plain text")
    if ignored_text:
        packed["parse_warning"]=(
            "Non-sequence text was detected in the .txt/.seq file. CloneOne kept only sequence-like IUPAC DNA tokens instead of stripping arbitrary words into A/C/G/T letters. Verify the imported sequence before continuing."
        )
    return [packed]


def extract_feature_sequence(record, feature):
    """Return a normalized feature sequence, including compound/circular features."""
    seq=(record or {}).get("sequence","")
    if not seq or not feature:
        return seq
    parts=feature.get("parts") or [{
        "start":feature.get("start",0),
        "end":feature.get("end",len(seq)),
        "strand":feature.get("strand",1),
    }]
    chunks=[]
    for part in parts:
        start=max(0,int(part.get("start",0)))
        end=min(len(seq),int(part.get("end",len(seq))))
        chunk=seq[start:end]
        if int(part.get("strand",feature.get("strand",1)) or 1)==-1:
            chunk=reverse_complement(chunk)
        chunks.append(chunk)
    return "".join(chunks)


def coding_boundary_summary(seq, genetic_code=11):
    """Describe CDS-like start/stop boundaries without deciding whether cloning is allowed."""
    from Bio.Data import CodonTable
    seq=re.sub(r"\s","",str(seq or "").upper()).replace("U","T")
    try:
        table=CodonTable.unambiguous_dna_by_id[int(genetic_code)]
    except (KeyError, ValueError, TypeError) as exc:
        raise ValueError("Unsupported NCBI genetic code.") from exc
    stop_codons=set(table.stop_codons)
    alternative_starts=set(table.start_codons)-{"ATG"}
    unresolved=sorted(set(seq)-set("ACGT"))
    first=seq[:3] if len(seq)>=3 else ""
    last=seq[-3:] if len(seq)>=3 else ""
    in_frame=bool(seq) and len(seq)%3==0
    internal=[]
    if in_frame:
        for i in range(3,max(3,len(seq)-3),3):
            if seq[i:i+3] in stop_codons:
                internal.append(i+1)
    return {
        "length":len(seq),
        "in_frame":in_frame,
        "first_codon":first,
        "last_codon":last,
        "canonical_start":first=="ATG",
        "alternative_start":first in alternative_starts,
        "terminal_stop":last if last in stop_codons else "",
        "has_terminal_stop":last in stop_codons,
        "internal_stop_positions":internal,
        "unresolved_symbols":unresolved,
        "genetic_code":int(genetic_code),
        "complete_cds_candidate":bool(len(seq)>=6 and in_frame and not unresolved and
            first in set(table.start_codons) and last in stop_codons and not internal),
    }


def sequence_orientation_summary(seq, genetic_code=11):
    """Whole-input start/stop screen; no automatic strand changes or gene assignment."""
    forward=coding_boundary_summary(seq,genetic_code)
    reverse=coding_boundary_summary(str(Seq(re.sub(r"\s","",str(seq or "")).upper().replace("U","T")).reverse_complement()),genetic_code)
    # The quick screen uses the three requested common bacterial starts.
    candidates=[label for label,item in (("Forward",forward),("Reverse",reverse))
                if item["complete_cds_candidate"] and item["first_codon"] in {"ATG","GTG","TTG"}]
    orientation=candidates[0] if len(candidates)==1 else "Ambiguous — both strands" if len(candidates)==2 else "Unknown — no complete CDS"
    return {"orientation":orientation,"forward":forward,"reverse":reverse,
        "evidence":"Whole-input CDS boundary screen", "genetic_code":int(genetic_code),
        "limitation":"A complete start-to-stop candidate is not proof of gene identity. Partial genes, UTRs, introns, circular genes and noncoding inputs require the appropriate analysis tool."}


def remove_terminal_stop_codon(seq):
    """Remove a terminal in-frame stop codon (TAA/TAG/TGA) when present.

    Returns ``(sequence, removed_stop)`` so UI code can report exactly what changed.
    The helper does not infer whether removal is biologically appropriate; that remains
    an explicit user choice based on the downstream vector/fusion design.
    A stop-like triplet that is out of frame (length not divisible by 3) is left in place.
    """
    seq=(seq or "").upper()
    if len(seq)>=3 and len(seq)%3==0 and seq[-3:] in {"TAA","TAG","TGA"}:
        return seq[:-3],seq[-3:]
    return seq,""


def parse_fastq_upload(uploaded_file,max_reads=500):
    if uploaded_file is None:return []
    raw=uploaded_file.getvalue()
    if uploaded_file.name.lower().endswith(".gz"):raw=gzip.decompress(raw)
    text=raw.decode("utf-8",errors="replace")
    reads=[]
    for i,rec in enumerate(SeqIO.parse(io.StringIO(text),"fastq")):
        if i>=max_reads:break
        reads.append(str(rec.seq).upper())
    return reads

def parse_fasta_upload(uploaded_file):
    text=uploaded_file.getvalue().decode("utf-8",errors="replace")
    records=list(SeqIO.parse(io.StringIO(text),"fasta"))
    if records:
        return [(rec.id or uploaded_file.name,str(rec.seq).upper()) for rec in records]
    seq=clean_sequence(text)
    return [(uploaded_file.name,seq)] if seq else []

def parse_genbank_bytes(raw):
    text=raw.decode("utf-8",errors="replace")
    rec=SeqIO.read(io.StringIO(text),"genbank")
    return str(rec.seq).upper(),_record_features(rec),rec.annotations.get("topology","linear")

def make_genbank(sequence,name,topology="circular",features=None):
    from cloneone.services.construct_validation import annotated_genbank
    return annotated_genbank(name,sequence,features,topology=topology)
