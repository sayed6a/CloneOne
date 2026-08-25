#!/usr/bin/env python3
"""
snapgene_probe.py

Standalone diagnostic tool for native SnapGene .dna files.

Purpose
-------
This script does NOT modify CloneOne. It helps verify exactly what sequence is
stored in a real SnapGene binary .dna file before we change CloneOne again.

It:
1. Verifies the native SnapGene binary cookie.
2. Lists all SnapGene TLV blocks and their byte ranges.
3. Detects uncompressed DNA block 0 or compressed DNA block 1.
4. Extracts sequence using sgffp (supports modern compressed files).
5. Independently extracts block-0 DNA when present.
6. Optionally compares the result with Biopython.
7. Checks that strings such as "SnapGene" and metadata after DNA were NOT
   included in the recovered sequence.
8. Writes a FASTA containing only the recovered plasmid sequence.
9. Writes a text diagnostic report.

Usage
-----
    python snapgene_probe.py plasmid.dna

Requirements
------------
    pip install sgffp biopython
"""

from __future__ import annotations

import argparse
import io
import struct
import sys
from pathlib import Path

DNA_ALLOWED = set("ACGTRYSWKMBDHVN")


def _packet_at(raw: bytes, pos: int):
    """Return one bounded TLV packet at *pos*, or ``None`` if it is not valid."""
    total = len(raw)
    if pos < 0 or total - pos < 5:
        return None
    packet_type = raw[pos]
    length = struct.unpack(">I", raw[pos + 1 : pos + 5])[0]
    payload_start = pos + 5
    payload_end = payload_start + length
    if payload_end > total:
        return None
    return {
        "type": packet_type,
        "length": length,
        "header_start": pos,
        "payload_start": payload_start,
        "payload_end": payload_end,
        "payload": raw[payload_start:payload_end],
    }


_RECOVERY_SIGNATURES = {
    0x05: (b"<?xml", b"<Primers"),
    0x06: (b"<?xml", b"<Notes"),
    0x08: (b"<?xml", b"<AdditionalSequenceProperties"),
    0x0A: (b"<?xml", b"<Features"),
}


def _looks_like_recoverable_metadata(packet) -> bool:
    signatures = _RECOVERY_SIGNATURES.get(packet["type"])
    if not signatures:
        return False
    payload = packet["payload"].lstrip()
    return any(payload.startswith(signature) for signature in signatures)


def _find_next_recoverable_packet(raw: bytes, start: int):
    """Resynchronise after damaged metadata without scanning text as DNA."""
    for pos in range(max(0, start), max(0, len(raw) - 4)):
        packet = _packet_at(raw, pos)
        if packet is not None and _looks_like_recoverable_metadata(packet):
            return packet
    return None


def iter_snapgene_packets(raw: bytes, strict: bool = False):
    """Yield TLV packets, tolerating malformed trailing metadata in normal mode."""
    pos = 0
    total = len(raw)
    while pos < total:
        packet = _packet_at(raw, pos)
        if packet is None:
            if strict:
                if total - pos < 5:
                    raise ValueError(f"Truncated packet header at byte {pos}.")
                packet_type = raw[pos]
                length = struct.unpack(">I", raw[pos + 1 : pos + 5])[0]
                raise ValueError(
                    f"Packet 0x{packet_type:02X} at byte {pos} declares "
                    f"{length} bytes, but the file ends at byte {total}."
                )
            recovered = _find_next_recoverable_packet(raw, pos + 1)
            if recovered is None:
                return
            packet = recovered
        yield packet
        pos = packet["payload_end"]


def validate_cookie(raw: bytes):
    """Validate the mandatory cookie, then return a tolerant packet inventory."""
    if not raw:
        raise ValueError("Empty file.")
    first = _packet_at(raw, 0)
    if first is None:
        raise ValueError("Truncated SnapGene cookie packet.")
    if first["type"] != 0x09:
        raise ValueError(
            f"Not a native SnapGene file: first block is 0x{first['type']:02X}, "
            "expected cookie block 0x09."
        )
    payload = first["payload"]
    if len(payload) < 8 or payload[:8] != b"SnapGene":
        raise ValueError(
            "Not a native SnapGene file: binary cookie does not begin with 'SnapGene'."
        )
    return list(iter_snapgene_packets(raw, strict=False))

def normalize_sequence(seq: str) -> str:
    seq = "".join(seq.split()).upper().replace("U", "T")
    invalid = sorted(set(seq) - DNA_ALLOWED)
    if invalid:
        raise ValueError(
            "Recovered sequence contains non-IUPAC DNA symbols: "
            + ", ".join(repr(x) for x in invalid[:20])
        )
    return seq


def extract_uncompressed_block0(packets):
    dna = [p for p in packets if p["type"] == 0x00]
    if not dna:
        return None
    if len(dna) != 1:
        raise ValueError(f"Expected one block-0 DNA packet, found {len(dna)}.")

    packet = dna[0]
    payload = packet["payload"]
    if len(payload) < 2:
        raise ValueError("Block-0 DNA packet is too short.")

    flags = payload[0]
    try:
        sequence = payload[1:].decode("ascii")
    except UnicodeDecodeError as exc:
        raise ValueError("Block-0 DNA sequence is not ASCII.") from exc

    return {
        "sequence": normalize_sequence(sequence),
        "flags": flags,
        "topology": "circular" if flags & 0x01 else "linear",
        "packet": packet,
    }


def extract_with_sgffp(raw: bytes):
    try:
        from sgffp import SgffReader
    except ImportError as exc:
        raise RuntimeError(
            "sgffp is not installed. Run: python -m pip install sgffp"
        ) from exc

    try:
        sgff = SgffReader.from_bytes(raw)
    except Exception as full_error:
        # Isolate sequence extraction from malformed trailing metadata.
        packets = validate_cookie(raw)
        cookie = next((p for p in packets if p["type"] == 0x09), None)
        dna = next((p for p in packets if p["type"] in {0x00, 0x01}), None)
        if cookie is None or dna is None:
            raise full_error
        minimal = (
            raw[cookie["header_start"] : cookie["payload_end"]]
            + raw[dna["header_start"] : dna["payload_end"]]
        )
        try:
            sgff = SgffReader.from_bytes(minimal)
        except Exception:
            raise full_error
    model = sgff.sequence

    sequence = normalize_sequence(str(model.value))
    topology = str(getattr(model, "topology", "linear") or "linear").lower()
    if topology not in {"linear", "circular"}:
        topology = "linear"

    return {
        "sequence": sequence,
        "topology": topology,
        "types": list(getattr(sgff, "types", []) or []),
    }


def extract_with_biopython(raw: bytes):
    try:
        from Bio import SeqIO
    except ImportError:
        return None, "Biopython is not installed."

    try:
        rec = SeqIO.read(io.BytesIO(raw), "snapgene")
        return {
            "sequence": normalize_sequence(str(rec.seq)),
            "topology": str(rec.annotations.get("topology", "linear")),
            "name": rec.name,
            "features": len(rec.features),
        }, ""
    except Exception as exc:
        return None, f"{type(exc).__name__}: {exc}"


def naive_letter_scan(raw: bytes) -> str:
    """
    Diagnostic only.

    Demonstrates why treating the whole .dna file as text is unsafe.
    It collects bytes that LOOK like DNA letters from the entire binary file.
    This result MUST NOT be used as the plasmid sequence.
    """
    chars = []
    for b in raw:
        c = chr(b).upper()
        if c in DNA_ALLOWED:
            chars.append(c)
    return "".join(chars)


def preview(seq: str, n: int = 60) -> str:
    if len(seq) <= n * 2:
        return seq
    return f"{seq[:n]} ... {seq[-n:]}"


def wrap_fasta(seq: str, width: int = 80):
    return "\n".join(seq[i:i+width] for i in range(0, len(seq), width))


def packet_name(packet_type: int) -> str:
    names = {
        0x00: "DNA sequence (uncompressed)",
        0x01: "DNA sequence (compressed)",
        0x05: "Primers",
        0x06: "Notes",
        0x07: "History tree",
        0x08: "Sequence properties",
        0x09: "SnapGene cookie",
        0x0A: "Features",
        0x0B: "History nodes",
        0x0E: "Custom enzyme sets",
        0x10: "Trace container",
        0x11: "Alignable sequences",
        0x14: "Strand colors",
        0x15: "Protein sequence",
        0x17: "Attachments",
        0x1B: "Trace alignment",
        0x1C: "Enzyme visibilities",
        0x1D: "History modifier",
        0x1E: "History content",
        0x20: "RNA sequence",
        0x22: "RNA structure",
    }
    return names.get(packet_type, "other / unknown")


def main():
    parser = argparse.ArgumentParser(
        description="Inspect and extract the true DNA sequence from a SnapGene .dna file."
    )
    parser.add_argument("dna_file", help="Path to a native SnapGene .dna file")
    parser.add_argument(
        "--no-write",
        action="store_true",
        help="Do not write extracted FASTA/report files",
    )
    args = parser.parse_args()

    path = Path(args.dna_file).expanduser().resolve()
    if not path.exists():
        raise SystemExit(f"File not found: {path}")

    raw = path.read_bytes()

    print("=" * 78)
    print("SNAPGENE BINARY DIAGNOSTIC")
    print("=" * 78)
    print(f"File: {path}")
    print(f"File size: {len(raw):,} bytes")

    packets = validate_cookie(raw)
    print("Native SnapGene cookie: VERIFIED")
    print()

    print("BLOCK TABLE")
    print("-" * 78)
    print(f"{'#':>3}  {'Type':>6}  {'Length':>10}  {'Payload bytes':>25}  Description")
    for i, p in enumerate(packets, 1):
        print(
            f"{i:>3}  0x{p['type']:02X}  {p['length']:>10,}  "
            f"{p['payload_start']:>10,}-{p['payload_end']-1:<10,}  "
            f"{packet_name(p['type'])}"
        )

    types = [p["type"] for p in packets]
    print()
    if 0x00 in types:
        print("DNA storage detected: block 0 (uncompressed DNA)")
    elif 0x01 in types:
        print("DNA storage detected: block 1 (compressed DNA)")
    else:
        print("WARNING: no known DNA block 0 or 1 was found.")

    print()
    print("AUTHORITATIVE SEQUENCE EXTRACTION")
    print("-" * 78)

    sgff = extract_with_sgffp(raw)
    seq = sgff["sequence"]

    print("Parser: sgffp")
    print(f"Topology: {sgff['topology']}")
    print(f"Sequence length: {len(seq):,} bp")
    print(f"Sequence preview: {preview(seq)}")
    print(f"Contains literal 'SNAPGENE': {'YES - PROBLEM' if 'SNAPGENE' in seq else 'NO'}")
    print(f"Contains comma: {'YES - PROBLEM' if ',' in seq else 'NO'}")

    block0 = extract_uncompressed_block0(packets)
    if block0 is not None:
        same = block0["sequence"] == seq
        p = block0["packet"]
        print()
        print("Independent raw block-0 extraction:")
        print(f"  Exact DNA payload bytes: {p['payload_start']+1:,}-{p['payload_end']-1:,}")
        print(f"  DNA length: {len(block0['sequence']):,} bp")
        print(f"  Topology: {block0['topology']}")
        print(f"  Matches sgffp exactly: {'YES' if same else 'NO'}")
        if not same:
            print("  WARNING: sgffp and raw block-0 extraction disagree.")

    bio, bio_error = extract_with_biopython(raw)
    print()
    print("Biopython comparison:")
    if bio is None:
        print(f"  Could not parse: {bio_error}")
    else:
        print(f"  Length: {len(bio['sequence']):,} bp")
        print(f"  Topology: {bio['topology']}")
        print(f"  Features: {bio['features']}")
        print(f"  Matches sgffp exactly: {'YES' if bio['sequence'] == seq else 'NO'}")

    naive = naive_letter_scan(raw)
    print()
    print("WHY WHOLE-FILE TEXT CLEANING IS WRONG")
    print("-" * 78)
    print(
        "If we scan the ENTIRE binary file and keep only DNA-looking letters, "
        "metadata also contributes characters."
    )
    print(f"Whole-file DNA-looking character count: {len(naive):,}")
    print(f"True plasmid sequence length:            {len(seq):,}")
    print(f"Difference:                              {len(naive)-len(seq):,}")
    print(f"Naive preview: {preview(naive)}")

    if len(naive) != len(seq):
        print("RESULT: whole-file cleaning WOULD contaminate the plasmid sequence.")
    else:
        print("RESULT: lengths happen to match, but whole-file cleaning is still unsafe.")

    fasta_path = path.with_name(path.stem + "_extracted.fasta")
    report_path = path.with_name(path.stem + "_snapgene_report.txt")

    report_lines = [
        "SnapGene diagnostic report",
        f"File: {path}",
        f"File size: {len(raw)} bytes",
        f"Packet types: {[f'0x{x:02X}' for x in types]}",
        f"Topology: {sgff['topology']}",
        f"True sequence length: {len(seq)} bp",
        f"Sequence first 60 bp: {seq[:60]}",
        f"Sequence last 60 bp: {seq[-60:]}",
        f"Contains SNAPGENE in extracted DNA: {'YES' if 'SNAPGENE' in seq else 'NO'}",
        f"Contains comma in extracted DNA: {'YES' if ',' in seq else 'NO'}",
        f"Naive whole-file DNA-like count: {len(naive)}",
        f"Naive minus true length: {len(naive)-len(seq)}",
    ]

    if block0 is not None:
        report_lines.extend([
            f"Raw block-0 length: {len(block0['sequence'])}",
            f"Raw block-0 matches sgffp: {block0['sequence'] == seq}",
        ])

    if bio is not None:
        report_lines.extend([
            f"Biopython length: {len(bio['sequence'])}",
            f"Biopython matches sgffp: {bio['sequence'] == seq}",
        ])
    else:
        report_lines.append(f"Biopython error: {bio_error}")

    if not args.no_write:
        fasta_path.write_text(
            f">{path.stem}|SnapGene_extracted|{sgff['topology']}|{len(seq)}bp\n"
            + wrap_fasta(seq)
            + "\n"
        )
        report_path.write_text("\n".join(report_lines) + "\n")

        print()
        print("OUTPUT FILES")
        print("-" * 78)
        print(f"Extracted FASTA: {fasta_path}")
        print(f"Diagnostic report: {report_path}")

    print()
    print("INTERPRETATION")
    print("-" * 78)
    print(
        "The sequence printed above is the sequence CloneOne should use. "
        "The word 'SnapGene', commas, Notes, Features, Primers, History, and "
        "other binary/XML content must never be passed to clean_sequence()."
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        sys.exit(1)
