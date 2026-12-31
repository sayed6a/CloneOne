#!/usr/bin/env python3
"""Defensive diagnostic helpers for native SnapGene ``.dna`` files.

Sequence extraction and annotation/container walking are deliberately separate.
The DNA sequence is accepted only from SnapGene's sequence model (sgffp) or an
explicit native DNA packet.  Metadata bytes are never scanned for A/T/G/C.
"""
from __future__ import annotations

import argparse
import io
import struct
import sys
from pathlib import Path

DNA_ALLOWED = set("ACGTRYSWKMBDHVN")

# SnapGene blocks observed in current readers/writers.  2, 3, 13 and 35 are
# generated/cache blocks and may safely be omitted from an annotation-only
# reconstruction.
KNOWN_TOP_LEVEL_TYPES = {
    0x00, 0x01, 0x02, 0x03, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0A, 0x0B,
    0x0D, 0x0E, 0x10, 0x11, 0x12, 0x14, 0x15, 0x17, 0x1B, 0x1C, 0x1D,
    0x1E, 0x20, 0x22, 0x23,
}
XML_LIKE_TYPES = {0x05, 0x06, 0x08, 0x0A, 0x0E, 0x11, 0x14, 0x17, 0x1C}
SKIPPABLE_CACHE_TYPES = {0x02, 0x03, 0x0D, 0x23}


def _packet_at(raw: bytes, pos: int):
    total = len(raw)
    if pos < 0 or total - pos < 5:
        raise ValueError(f"Truncated packet header at byte {pos}.")
    packet_type = raw[pos]
    length = struct.unpack(">I", raw[pos + 1:pos + 5])[0]
    payload_start = pos + 5
    payload_end = payload_start + length
    if payload_end > total:
        raise ValueError(
            f"Packet 0x{packet_type:02X} at byte {pos} declares {length} bytes, "
            f"but the file ends at byte {total}."
        )
    return {
        "type": packet_type,
        "length": length,
        "header_start": pos,
        "payload_start": payload_start,
        "payload_end": payload_end,
        "payload": raw[payload_start:payload_end],
        "recovered": False,
    }


def validate_signature(raw: bytes):
    """Validate only the mandatory native SnapGene cookie packet.

    Critically, this function does *not* require every later cache/history packet
    to be walkable before the molecule sequence can be recovered.
    """
    if not raw:
        raise ValueError("Empty file.")
    try:
        first = _packet_at(raw, 0)
    except ValueError as exc:
        # A text file merely renamed .dna often begins with printable text such
        # as "SnapGene ...".  Preserve CloneOne's established, user-facing
        # rejection message rather than exposing a nonsensical TLV length.
        raise ValueError(
            "Not a native SnapGene file: binary cookie packet is missing or malformed."
        ) from exc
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
    return first


def iter_snapgene_packets(raw: bytes):
    """Strict TLV walker retained for diagnostics and normal containers."""
    pos = 0
    while pos < len(raw):
        packet = _packet_at(raw, pos)
        yield packet
        pos = packet["payload_end"]


def _payload_looks_plausible(packet: dict) -> bool:
    """Conservative structural check for a resynchronised metadata packet."""
    packet_type = packet["type"]
    payload = packet["payload"]
    if packet_type not in KNOWN_TOP_LEVEL_TYPES:
        return False
    if packet_type in XML_LIKE_TYPES and payload:
        stripped = payload.lstrip()
        # XML-like SnapGene metadata. Some blocks begin with a root element,
        # others with an XML declaration.
        return stripped.startswith(b"<")
    return True


def _walk_chain_to_eof(raw: bytes, start: int):
    packets = []
    pos = start
    try:
        while pos < len(raw):
            packet = _packet_at(raw, pos)
            if not _payload_looks_plausible(packet):
                return None
            packets.append(packet)
            pos = packet["payload_end"]
    except ValueError:
        return None
    if pos != len(raw):
        return None
    # One accidental binary pattern is too weak to call a recovery. Require a
    # meaningful suffix, including at least one recognisable XML metadata block.
    if len(packets) < 2 or not any(p["type"] in XML_LIKE_TYPES for p in packets):
        return None
    return packets


def _find_metadata_resync(raw: bytes, start: int):
    """Find a high-confidence TLV suffix after a damaged/legacy cache region.

    This searches packet *headers and declared lengths*, never nucleotide-looking
    characters.  The accepted suffix must parse structurally all the way to EOF.
    """
    for pos in range(max(0, start), max(0, len(raw) - 4)):
        if raw[pos] not in KNOWN_TOP_LEVEL_TYPES:
            continue
        chain = _walk_chain_to_eof(raw, pos)
        if chain is not None:
            for packet in chain:
                packet["recovered"] = True
            return chain
    return None


def scan_snapgene_packets(raw: bytes):
    """Return recoverable top-level packets plus a non-fatal container warning.

    Normal files are walked strictly. If a later cache/unknown region has an
    implausible length, a structurally valid metadata suffix may be recovered.
    Sequence recovery is never based on that resynchronisation.
    """
    validate_signature(raw)
    packets = []
    pos = 0
    warning = ""
    sequence_seen = False
    while pos < len(raw):
        try:
            packet = _packet_at(raw, pos)
        except ValueError as exc:
            if sequence_seen:
                suffix = _find_metadata_resync(raw, pos + 1)
                if suffix:
                    recovered_at = suffix[0]["header_start"]
                    warning = (
                        f"SnapGene container warning: {exc} "
                        f"Skipped opaque/legacy bytes {pos}-{recovered_at - 1} and "
                        f"resynchronised metadata at byte {recovered_at}."
                    )
                    packets.extend(suffix)
                    return packets, warning
                # Sequence is already securely bounded.  Unknown/malformed trailing
                # metadata is therefore a warning, not a reason to reject the DNA.
                warning = (
                    f"SnapGene container warning: {exc} Metadata scanning stopped at "
                    f"byte {pos}; the validated sequence packet is still usable."
                )
                return packets, warning
            raise
        packets.append(packet)
        if packet["type"] in {0x00, 0x01}:
            sequence_seen = True
        pos = packet["payload_end"]
    return packets, warning


def validate_cookie(raw: bytes):
    """Backward-compatible helper returning defensively recoverable packets."""
    packets, _warning = scan_snapgene_packets(raw)
    return packets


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
    dna = [p for p in packets if p["type"] == 0x00 and not p.get("recovered")]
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
            "sgffp is not installed. Run: python -m pip install 'sgffp>=0.21,<0.23'"
        ) from exc
    sgff = SgffReader.from_bytes(raw)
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
    """Diagnostic demonstration only; never used for sequence extraction."""
    return "".join(chr(b).upper() for b in raw if chr(b).upper() in DNA_ALLOWED)


def preview(seq: str, n: int = 60) -> str:
    if len(seq) <= n * 2:
        return seq
    return f"{seq[:n]} ... {seq[-n:]}"


def wrap_fasta(seq: str, width: int = 80):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def packet_name(packet_type: int) -> str:
    names = {
        0x00: "DNA sequence (uncompressed)",
        0x01: "DNA sequence (compressed)",
        0x02: "auto-generated cache",
        0x03: "auto-generated cache",
        0x05: "Primers",
        0x06: "Notes",
        0x07: "History tree",
        0x08: "Sequence properties",
        0x09: "SnapGene cookie",
        0x0A: "Features",
        0x0B: "History nodes",
        0x0D: "auto-generated cache",
        0x0E: "Custom enzyme sets",
        0x10: "Trace container",
        0x11: "Alignable/history data",
        0x14: "Strand colors",
        0x15: "Protein sequence",
        0x17: "Attachments/alignments",
        0x1B: "Trace alignment",
        0x1C: "Enzyme visibilities",
        0x1D: "History modifier",
        0x1E: "History content",
        0x20: "RNA sequence",
        0x22: "RNA structure",
    }
    return names.get(packet_type, "other / unknown")


def main():
    parser = argparse.ArgumentParser(description="Inspect a native SnapGene .dna file defensively.")
    parser.add_argument("dna_file")
    parser.add_argument("--no-write", action="store_true")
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
    validate_signature(raw)
    print("Native SnapGene cookie: VERIFIED")

    packets, container_warning = scan_snapgene_packets(raw)
    print("\nBLOCK TABLE")
    print("-" * 78)
    for i, p in enumerate(packets, 1):
        recovery = " [recovered suffix]" if p.get("recovered") else ""
        print(
            f"{i:>3}  0x{p['type']:02X}  {p['length']:>10,}  "
            f"{p['payload_start']:>10,}-{p['payload_end'] - 1:<10,}  "
            f"{packet_name(p['type'])}{recovery}"
        )
    if container_warning:
        print(f"WARNING: {container_warning}")

    # Prefer sgffp; native block 0 is a validated fallback, never a whole-file scan.
    parser_used = "sgffp"
    try:
        authoritative = extract_with_sgffp(raw)
    except Exception as exc:
        block0 = extract_uncompressed_block0(packets)
        if block0 is None:
            raise
        authoritative = block0
        parser_used = "native block-0 fallback"
        print(f"\nsgffp warning: {type(exc).__name__}: {exc}")

    seq = authoritative["sequence"]
    print("\nAUTHORITATIVE SEQUENCE EXTRACTION")
    print("-" * 78)
    print(f"Parser: {parser_used}")
    print(f"Topology: {authoritative['topology']}")
    print(f"Sequence length: {len(seq):,} bp")
    print(f"Sequence preview: {preview(seq)}")

    block0 = extract_uncompressed_block0(packets)
    if block0 is not None:
        p = block0["packet"]
        print("\nIndependent block-0 boundary:")
        print(f"  DNA payload bytes: {p['payload_start'] + 1:,}-{p['payload_end'] - 1:,}")
        print(f"  DNA length: {len(block0['sequence']):,} bp")
        print(f"  Matches authoritative sequence: {'YES' if block0['sequence'] == seq else 'NO'}")

    bio, bio_error = extract_with_biopython(raw)
    print("\nBiopython comparison:")
    if bio is None:
        print(f"  Could not parse full container: {bio_error}")
    else:
        print(f"  Length: {len(bio['sequence']):,} bp; features: {bio['features']}")
        print(f"  Matches authoritative sequence: {'YES' if bio['sequence'] == seq else 'NO'}")

    naive = naive_letter_scan(raw)
    print("\nWHOLE-FILE LETTER SCAN (DIAGNOSTIC ONLY; NEVER USED)")
    print(f"DNA-looking bytes in whole binary: {len(naive):,}")
    print(f"True plasmid sequence length:      {len(seq):,}")

    if not args.no_write:
        fasta_path = path.with_name(path.stem + "_extracted.fasta")
        report_path = path.with_name(path.stem + "_snapgene_report.txt")
        fasta_path.write_text(
            f">{path.stem}|SnapGene_extracted|{authoritative['topology']}|{len(seq)}bp\n"
            + wrap_fasta(seq) + "\n",
            encoding="utf-8",
        )
        report_path.write_text("\n".join([
            "SnapGene diagnostic report",
            f"File: {path}",
            f"File size: {len(raw)} bytes",
            f"Packet types: {[f'0x{x:02X}' for x in [p['type'] for p in packets]]}",
            f"Container warning: {container_warning or 'none'}",
            f"Parser: {parser_used}",
            f"Topology: {authoritative['topology']}",
            f"True sequence length: {len(seq)} bp",
            f"Biopython: {bio_error or 'success'}",
        ]) + "\n", encoding="utf-8")
        print(f"\nExtracted FASTA: {fasta_path}")
        print(f"Diagnostic report: {report_path}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        sys.exit(1)
