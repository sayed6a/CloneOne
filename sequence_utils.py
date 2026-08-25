from __future__ import annotations
import gzip, io, re, struct
from pathlib import Path
from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation

from snapgene_probe import (
    validate_cookie as _probe_validate_cookie,
    extract_with_sgffp as _probe_extract_with_sgffp,
    extract_uncompressed_block0 as _probe_extract_uncompressed_block0,
)

from cloneone import __version__

IUPAC_DNA=set("ACGTRYSWKMBDHVN")

SEQUENCE_UPLOAD_EXTENSIONS = [
    "fasta", "fa", "fas", "fna", "ffn", "frn",
    "txt", "seq", "gb", "gbk", "gbff", "genbank", "ape", "embl", "dna",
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
    c=[b for b in seq.upper() if b in "ACGT"]
    return 0.0 if not c else 100*(c.count("G")+c.count("C"))/len(c)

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
    """Extract the exact native SnapGene DNA packet and basic container metadata.

    This deliberately does not infer sequence from printable text in the file.
    The literal ``SnapGene`` string belongs to the mandatory cookie packet, not
    to the nucleotide sequence.  The sequence is the bytes after the flag byte
    in the single ``0x00`` DNA packet.
    """
    if not raw:
        raise ValueError("Empty SnapGene file.")
    # Native SnapGene starts with packet type 0x09, a 4-byte length, and a
    # cookie payload beginning with the eight ASCII bytes ``SnapGene``.  Check
    # this before interpreting arbitrary text as packet lengths.
    if len(raw) < 13 or raw[0] != 0x09 or raw[5:13] != b"SnapGene":
        raise ValueError(
            "Not a native SnapGene .dna file: the SnapGene binary cookie packet is missing."
        )
    packets=list(_iter_snapgene_packets(raw))
    first_type,first_data=packets[0]
    if first_type != 0x09 or len(first_data) < 8 or first_data[:8] != b"SnapGene":
        raise ValueError(
            "Not a native SnapGene .dna file: the SnapGene binary cookie packet is missing."
        )
    dna_packets=[payload for packet_type,payload in packets if packet_type==0x00]
    if len(dna_packets) != 1:
        raise ValueError(
            f"Expected exactly one SnapGene DNA packet, found {len(dna_packets)}."
        )
    payload=dna_packets[0]
    if len(payload) < 2:
        raise ValueError("SnapGene DNA packet does not contain a nucleotide sequence.")
    flags=payload[0]
    try:
        sequence=payload[1:].decode("ascii").upper()
    except UnicodeDecodeError as exc:
        raise ValueError("SnapGene DNA packet is not ASCII nucleotide data.") from exc
    ok,msg=validate_dna(sequence)
    if not ok:
        raise ValueError(f"Invalid nucleotide data in SnapGene DNA packet: {msg}")
    return {
        "sequence":sequence,
        "topology":"circular" if flags & 0x01 else "linear",
        "packet_count":len(packets),
        "packet_types":[packet_type for packet_type,_payload in packets],
        "dna_packet_length":len(sequence),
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
        try:
            if getattr(sgff,"has_notes",False):
                notes=sgff.notes
                description=str(getattr(notes,"description","") or "").strip()
                if description:
                    rec.description=description
        except Exception:
            pass
        try:
            if getattr(sgff,"has_features",False):
                for feature in sgff.features:
                    sf=_sgff_feature_to_seqfeature(feature,len(sequence),topology)
                    if sf is not None:
                        rec.features.append(sf)
        except Exception:
            pass
        return (rec,{
            "sequence":sequence,
            "topology":topology,
            "packet_types":list(getattr(sgff,"types",[]) or []),
            "packet_count":sum(len(v) if isinstance(v,list) else 1 for v in getattr(sgff,"blocks",{}).values()),
            "dna_packet_length":len(sequence),
            "parser":"sgffp",
        }),""
    except Exception as exc:
        return None,f"sgffp parser error: {exc}"


def _repaired_snapgene_metadata_record(raw: bytes, packets, fallback_name: str):
    """Build a small valid SnapGene stream from recoverable annotation packets."""
    keep_types={0x09,0x00,0x05,0x06,0x0A}
    selected=[p for p in packets if p.get("type") in keep_types]
    if not any(p.get("type")==0x00 for p in selected):
        return None
    repaired=b"".join(raw[p["header_start"]:p["payload_end"]] for p in selected)
    try:
        return SeqIO.read(io.BytesIO(repaired),"snapgene")
    except Exception:
        return None


def _parse_snapgene_upload(raw: bytes, fallback_name: str):
    """Recover SnapGene DNA before independently attempting optional metadata.

    A valid cookie plus DNA block is sufficient to recover the molecule. Broken
    Notes/History/property packets later in the file must never invalidate that
    sequence. Uncompressed block 0 is decoded directly; compressed block 1 is
    delegated to sgffp with a cookie+DNA-only fallback.
    """
    if not raw or len(raw)<13 or raw[0]!=0x09 or raw[5:13]!=b"SnapGene":
        raise ValueError(
            "Not a native SnapGene .dna file: the SnapGene binary cookie packet is missing."
        )

    packets=_probe_validate_cookie(raw)
    packet_types=[p["type"] for p in packets]

    block0=_probe_extract_uncompressed_block0(packets)
    if block0 is not None:
        authoritative={
            "sequence":block0["sequence"],
            "topology":block0["topology"],
            "packet_types":packet_types,
            "packet_count":len(packet_types),
            "dna_packet_length":len(block0["sequence"]),
            "parser":"native block 0",
            "extraction_source":"snapgene_probe",
        }
    else:
        try:
            probe=_probe_extract_with_sgffp(raw)
        except Exception as exc:
            if 0x01 in packet_types:
                raise ValueError(
                    "This SnapGene file uses compressed DNA storage (block type 1), "
                    "but the sequence could not be decoded. Reinstall CloneOne dependencies "
                    "and retry with sgffp>=0.21."
                ) from exc
            raise ValueError("No recoverable SnapGene DNA block 0 or 1 was found.") from exc
        authoritative={
            "sequence":probe["sequence"],
            "topology":probe["topology"],
            "packet_types":packet_types,
            "packet_count":len(packet_types),
            "dna_packet_length":len(probe["sequence"]),
            "parser":"sgffp",
            "extraction_source":"snapgene_probe",
        }

    sgff_result,sgff_error=_parse_snapgene_with_sgffp(raw,fallback_name)
    sgff_rec=sgff_result[0] if sgff_result is not None else None
    warnings=[]
    try:
        rec=SeqIO.read(io.BytesIO(raw),"snapgene")
    except Exception as bio_exc:
        repaired=_repaired_snapgene_metadata_record(raw,packets,fallback_name)
        if repaired is not None:
            rec=repaired
            warnings.append(
                f"Biopython full-container parser warning: {bio_exc}; "
                "recoverable SnapGene feature/primer/notes packets were parsed independently."
            )
        elif sgff_rec is not None:
            rec=sgff_rec
            warnings.append(
                f"Biopython annotation parser warning: {bio_exc}; "
                "sgffp annotations were used where available."
            )
        else:
            rec=SeqRecord(
                Seq(authoritative["sequence"]),
                id=Path(fallback_name).stem,
                name=Path(fallback_name).stem,
                description="SnapGene DNA sequence; annotations could not be decoded",
            )
            rec.annotations["molecule_type"]="DNA"
            rec.annotations["topology"]=authoritative["topology"]
            warnings.append(f"Biopython annotation parser warning: {bio_exc}")
        if sgff_error:
            warnings.append(sgff_error)

    rec.seq=Seq(authoritative["sequence"])
    rec.annotations["molecule_type"]="DNA"
    rec.annotations["topology"]=authoritative["topology"]
    return rec,authoritative,"; ".join(warnings)

def parse_sequence_upload(uploaded_file):
    """Parse common molecular-sequence uploads into annotation-aware records.

    FASTA/plain-text inputs provide sequence only. GenBank/NCBI, EMBL and
    SnapGene ``.dna`` inputs retain record metadata, topology and annotated
    features (promoters, CDSs, tags, terminators, primer sites, etc.) whenever
    Biopython exposes them. Compound and circular feature locations are retained
    as ordered parts so feature extraction remains correct across the origin.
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

    if ext=="dna":
        # Native SnapGene files are binary packet containers.  The sequence is
        # read exclusively from the 0x00 DNA packet; all later packets are
        # metadata/annotations and can never contribute nucleotide characters.
        rec,native,parser_warning=_parse_snapgene_upload(raw,name)
        packed=pack(rec,"SnapGene DNA")
        packed["snapgene"]={
            "native_binary":True,
            "packet_count":native["packet_count"],
            "packet_types":native["packet_types"],
            "dna_packet_length":native["dna_packet_length"],
            "parser":native.get("parser","SnapGene"),
            "extraction_source":native.get("extraction_source","snapgene_probe"),
            "annotation_warning":parser_warning,
        }
        return [packed]

    text=raw.decode("utf-8",errors="replace")
    if ext in {"gb","gbk","gbff","genbank","ape"}:
        return [pack(rec,"GenBank") for rec in SeqIO.parse(io.StringIO(text),"genbank")]
    if ext=="embl":
        return [pack(rec,"EMBL") for rec in SeqIO.parse(io.StringIO(text),"embl")]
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


def coding_boundary_summary(seq):
    """Describe CDS-like start/stop boundaries without deciding whether cloning is allowed."""
    seq=re.sub(r"[^ACGT]","",(seq or "").upper())
    stop_codons={"TAA","TAG","TGA"}
    alternative_starts={"GTG","TTG","CTG"}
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
        "canonical_start":first=="ATG",
        "alternative_start":first in alternative_starts,
        "terminal_stop":last if last in stop_codons else "",
        "has_terminal_stop":last in stop_codons,
        "internal_stop_positions":internal,
    }


def remove_terminal_stop_codon(seq):
    """Remove a terminal in-frame stop codon (TAA/TAG/TGA) when present.

    Returns ``(sequence, removed_stop)`` so UI code can report exactly what changed.
    The helper does not infer whether removal is biologically appropriate; that remains
    an explicit user choice based on the downstream vector/fusion design.
    """
    seq=(seq or "").upper()
    if len(seq)>=3 and seq[-3:] in {"TAA","TAG","TGA"}:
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
    rec=SeqRecord(Seq(sequence),id=name,name=name[:16],description=f"Generated by CloneOne {__version__}")
    rec.annotations["molecule_type"]="DNA"
    rec.annotations["topology"]=topology
    for f in features or []:
        s=max(0,int(f["start"]));e=min(len(sequence),int(f["end"]))
        if e<=s:continue
        q=f.get("qualifiers") or {"label":[str(f.get("label","feature"))]}
        if "label" not in q:q["label"]=[str(f.get("label","feature"))]
        rec.features.append(SeqFeature(
            FeatureLocation(s,e,strand=int(f.get("strand",1) or 1)),
            type=f.get("type","misc_feature"),qualifiers=q
        ))
    h=io.StringIO();SeqIO.write(rec,h,"genbank")
    return h.getvalue()
