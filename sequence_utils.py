from __future__ import annotations
import gzip, io, re
from pathlib import Path
from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation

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
    """Normalize annotated features without discarding compound/circular locations."""
    features=[]
    for f in getattr(rec, "features", []) or []:
        qualifiers={k:(list(v) if isinstance(v,(list,tuple)) else [v]) for k,v in (f.qualifiers or {}).items()}
        label=""
        for key in ("label","name","gene","locus_tag","product","note"):
            vals=qualifiers.get(key) or []
            if vals and str(vals[0]).strip():
                label=str(vals[0]).strip()
                break
        location=f.location
        raw_parts=getattr(location,"parts",None) or [location]
        parts=[]
        for part in raw_parts:
            parts.append({
                "start":int(part.start),
                "end":int(part.end),
                "strand":getattr(part,"strand",None),
            })
        features.append({
            "type":f.type,
            "start":min((x["start"] for x in parts),default=int(location.start)),
            "end":max((x["end"] for x in parts),default=int(location.end)),
            "strand":getattr(location,"strand",None),
            "label":label,
            "parts":parts,
            "qualifiers":qualifiers,
        })
    return features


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
            "description":description if not description.startswith("<unknown") else "",
            "sequence":str(rec.seq).upper(),
            "features":_record_features(rec),
            "topology":topology,
            "format":fmt,
            "source_filename":name,
            "annotations":{k:_as_text(v) for k,v in annotations.items()},
        }

    if ext=="dna":
        # SnapGene .dna is a binary annotated-plasmid format, not FASTA text.
        # Biopython decodes the DNA packet plus Notes/Features/Primers packets.
        rec=SeqIO.read(io.BytesIO(raw),"snapgene")
        return [pack(rec,"SnapGene DNA")]

    text=raw.decode("utf-8",errors="replace")
    if ext in {"gb","gbk","gbff","genbank","ape"}:
        return [pack(rec,"GenBank") for rec in SeqIO.parse(io.StringIO(text),"genbank")]
    if ext=="embl":
        return [pack(rec,"EMBL") for rec in SeqIO.parse(io.StringIO(text),"embl")]
    if ext in {"fasta","fa","fas","fna","ffn","frn"}:
        return [pack(rec,"FASTA") for rec in SeqIO.parse(io.StringIO(text),"fasta")]

    # Plain .txt/.seq is deliberately permissive: FASTA when it actually starts
    # with a FASTA header, otherwise raw DNA text.
    stripped=text.lstrip()
    if stripped.startswith(">"):
        records=list(SeqIO.parse(io.StringIO(text),"fasta"))
        if records:
            return [pack(rec,"FASTA/text") for rec in records]
    seq=clean_sequence(text)
    if not seq:
        return []
    rec=SeqRecord(Seq(seq),id=Path(name).stem,name=Path(name).stem,description="Plain-text DNA sequence")
    rec.annotations["molecule_type"]="DNA"
    rec.annotations["topology"]="linear"
    return [pack(rec,"Plain text")]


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
