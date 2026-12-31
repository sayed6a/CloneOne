from __future__ import annotations

from dataclasses import asdict, dataclass
from io import BytesIO
from typing import Iterable

from cloneone.legacy.sequence_utils import gc_percent, reverse_complement

try:
    import primer3
except Exception:
    primer3 = None


DEFAULT_LADDER_CANDIDATES = (
    "GGTGCT",
    "GGTGGT",
    "GCATGC",
    "GCGTGC",
    "CGTGCT",
    "GGCGTT",
    "CCGCGT",
    "GCTGGC",
)


@dataclass
class PrimerMetrics:
    total_length: int
    annealing_length: int
    tm: float
    gc_ann: float
    gc_total: float
    overlap_tm: float | None = None
    full_oligo_thermodynamics: dict | None = None
    tm_method: str = "primer3"
    tm_note: str = ""


@dataclass
class PrimerCandidate:
    name: str
    sequence: str
    direction: str
    start: int
    end: int
    tm: float
    gc: float
    purpose: str = ""
    notes: str = ""
    template_length: int | None = None
    wraps_origin: bool = False

    @property
    def position_text(self) -> str:
        if self.wraps_origin and self.template_length:
            return f"{self.start + 1}-{self.template_length} / 1-{self.end}"
        return f"{self.start + 1}-{self.end}"

    def as_row(self) -> dict:
        row = asdict(self)
        row["position"] = self.position_text
        return row


@dataclass
class TmEstimate:
    """A melting temperature together with the method that produced it."""

    tm_c: float
    method: str
    note: str = ""

    @property
    def is_nearest_neighbor(self) -> bool:
        return self.method == "primer3"


def _wallace_tm(seq: str) -> float:
    return float(2 * (seq.count("A") + seq.count("T")) + 4 * (seq.count("G") + seq.count("C")))


def tm_estimate(seq: str) -> TmEstimate:
    """Calculate a Tm and report which method produced it.

    Primer3's nearest-neighbor model is used whenever it is installed and accepts the
    sequence. Primer3 rejects anything other than A/C/G/T, so a primer carrying
    ambiguous IUPAC letters (N, R, Y and the rest) falls back to the Wallace rule.
    That rule ignores salt and oligo concentration and diverges sharply for GC-rich
    or long primers, so the fallback is reported rather than applied silently.
    """
    seq = (seq or "").upper()
    if not seq:
        return TmEstimate(0.0, "none", "No sequence was supplied.")
    if primer3 is None:
        return TmEstimate(_wallace_tm(seq), "wallace",
                          "primer3 is not installed, so the approximate Wallace rule was used. "
                          "Install primer3-py for nearest-neighbor Tm values.")
    try:
        from cloneone.services.primer_thermodynamics import calculate_tm
        return TmEstimate(calculate_tm(seq), "primer3")
    except Exception as exc:  # noqa: BLE001 - Report the fallback instead of hiding it.
        ambiguous = sorted(set(seq) - set("ACGT"))
        detail = (f"ambiguous base(s) {', '.join(ambiguous)}" if ambiguous
                  else f"{type(exc).__name__}: {exc}")
        return TmEstimate(_wallace_tm(seq), "wallace",
                          f"primer3 could not calculate a nearest-neighbor Tm ({detail}); "
                          "the approximate Wallace rule was used. Confirm this Tm before ordering primers.")


def calc_tm(seq: str) -> float:
    """Tm in °C. Use :func:`tm_estimate` when the calculation method matters."""
    return tm_estimate(seq).tm_c


def build_cloning_primer(ann: str, site: str = "", leader: str = "", frame_bases: str = "") -> str:
    return (leader + site + frame_bases + ann).upper()


def primer_metrics(full: str, ann: str, overlap: str = "") -> PrimerMetrics:
    from cloneone.services.primer_thermodynamics import full_oligo_structures
    annealing_tm = tm_estimate(ann)
    return PrimerMetrics(
        len(full), len(ann), annealing_tm.tm_c, gc_percent(ann), gc_percent(full),
        calc_tm(overlap) if overlap else None,
        full_oligo_structures(full),
        annealing_tm.method, annealing_tm.note,
    )


def default_annealing_primers(template: str, n: int = 20):
    return template[:n], reverse_complement(template[-n:])


def optimize_terminal_annealing_primers(
    template: str,
    target_tm: float = 60.0,
    min_len: int = 18,
    max_len: int = 28,
) -> tuple[str, str]:
    """Choose terminal cloning-primer annealing regions using primer3-backed Tm scoring.

    The forward primer must start at the 5′ end of the construct and the reverse
    primer must end at the 3′ end. Length is allowed to move away from 20 nt so
    the matched region approaches the requested Tm. ``calc_tm`` uses primer3 when
    installed and falls back to a simple rule only when primer3 is unavailable.
    """
    template=(template or "").upper()
    if len(template) < min_len:
        raise ValueError(f"Template must be at least {min_len} bp for cloning-primer design.")
    max_len=min(int(max_len),len(template))
    min_len=min(int(min_len),max_len)

    def score(seq: str) -> tuple[float,float,int]:
        tm=calc_tm(seq)
        gc=gc_percent(seq)
        # Tm is primary; moderate GC and a 3′ G/C are small tie-breakers.
        s=abs(tm-target_tm)
        if gc < 35 or gc > 65:
            s += min(abs(gc-50)/12.0,3.0)
        if seq[-1] not in "GC":
            s += 0.35
        s += abs(len(seq)-20)*0.03
        return s,abs(tm-target_tm),len(seq)

    forward_candidates=[template[:n] for n in range(min_len,max_len+1)]
    reverse_candidates=[reverse_complement(template[-n:]) for n in range(min_len,max_len+1)]
    forward=min(forward_candidates,key=score)
    reverse=min(reverse_candidates,key=score)
    return forward,reverse


def _site_positions(seq: str, site: str) -> list[int]:
    seq = seq.upper()
    site = site.upper()
    out = []
    start = 0
    while site and True:
        pos = seq.find(site, start)
        if pos < 0:
            break
        out.append(pos)
        start = pos + 1
    return out


def validate_ladder(
    ladder: str,
    own_site: str,
    other_sites: Iterable[str] = (),
    frame_bases: str = "",
    annealing: str = "",
) -> tuple[bool, list[str]]:
    """Check a 6-nt 5' clamp/ladder for unintended selected restriction sites.

    The selected recognition sequence is intentionally allowed exactly once at the
    ladder/site boundary. Any additional selected site in the ladder or across the
    site/annealing junction is flagged.
    """
    ladder = (ladder or "").upper()
    own_site = (own_site or "").upper()
    frame_bases = (frame_bases or "").upper()
    annealing = (annealing or "").upper()
    warnings: list[str] = []
    if len(ladder) != 6 or any(b not in "ACGT" for b in ladder):
        warnings.append("Ladder/clamp must contain exactly 6 DNA bases (A/C/G/T).")
        return False, warnings

    sites = [s.upper() for s in [own_site, *other_sites] if s]
    full = ladder + own_site + frame_bases + annealing
    intended_start = len(ladder)

    for site in dict.fromkeys(sites):
        positions = _site_positions(full, site)
        if site == own_site:
            unintended = [p for p in positions if p != intended_start]
            if intended_start not in positions:
                warnings.append(f"Expected {site} site is not present at the intended position.")
            if unintended:
                warnings.append(
                    f"The complete primer creates an additional {site} recognition site at position(s) "
                    + ", ".join(str(p + 1) for p in unintended)
                    + "."
                )
        elif positions:
            warnings.append(
                f"The complete primer also contains the other selected site {site} at position(s) "
                + ", ".join(str(p + 1) for p in positions)
                + "."
            )
        if site in ladder:
            warnings.append(f"The 6-base ladder itself contains selected recognition site {site}.")

    return not warnings, warnings


def suggest_ladder(
    own_site: str,
    other_sites: Iterable[str] = (),
    frame_bases: str = "",
    annealing: str = "",
    preferred: Iterable[str] = DEFAULT_LADDER_CANDIDATES,
) -> str:
    for candidate in preferred:
        ok, _ = validate_ladder(candidate, own_site, other_sites, frame_bases, annealing)
        if ok:
            return candidate
    # Deterministic fallback search over balanced 6-mers.
    bases = "GCTA"
    for i in range(4 ** 6):
        x = i
        chars = []
        for _ in range(6):
            chars.append(bases[x % 4])
            x //= 4
        candidate = "".join(chars)
        gc = gc_percent(candidate)
        if 50 <= gc <= 83:
            ok, _ = validate_ladder(candidate, own_site, other_sites, frame_bases, annealing)
            if ok:
                return candidate
    return "GGTGCT"


def primer_annealing_guidance(forward_ann: str, reverse_ann: str) -> dict:
    """Return starting annealing temperatures based on matched regions only.

    5' ladders, restriction sites and other non-complementary tails are deliberately
    excluded from Tm/Ta calculations.
    """
    forward = tm_estimate(forward_ann)
    reverse = tm_estimate(reverse_ann)
    f_tm, r_tm = forward.tm_c, reverse.tm_c
    low_tm = min(f_tm, r_tm)
    max_len = max(len(forward_ann), len(reverse_ann))
    taq = max(45.0, min(68.0, low_tm - 5.0))
    # Thermo Fisher Phusion guidance: <=20 nt use lower Tm; >20 nt use lower Tm +3 C.
    phusion = min(72.0, low_tm if max_len <= 20 else low_tm + 3.0)
    return {
        "forward_tm": f_tm,
        "reverse_tm": r_tm,
        "taq_start_c": taq,
        "phusion_hf_start_c": phusion,
        "platinum_superfi_ii_start_c": 60.0,
        "forward_tm_method": forward.method,
        "reverse_tm_method": reverse.method,
        # Annealing temperatures inherit the weaker method whenever either Tm fell back.
        "tm_notes": [note for note in (forward.note, reverse.note) if note],
    }


def _linear_candidate(seq: str, start: int, length: int, direction: str) -> tuple[str, int, int] | None:
    n = len(seq)
    if direction == "forward":
        s = start
        e = s + length
        if s < 0 or e > n:
            return None
        return seq[s:e], s, e
    e = start
    s = e - length
    if s < 0 or e > n:
        return None
    return reverse_complement(seq[s:e]), s, e


def _circular_slice(seq: str, start: int, length: int) -> str:
    n=len(seq)
    return "".join(seq[(start+i) % n] for i in range(length))


def choose_primer_near(
    seq: str,
    desired_position: int,
    direction: str,
    name: str,
    purpose: str,
    target_tm: float = 60.0,
    min_len: int = 18,
    max_len: int = 25,
    search_radius: int = 30,
    circular: bool = False,
) -> PrimerCandidate:
    """Choose a practical primer near a requested coordinate.

    For circular templates, coordinates can be outside 0..len(seq); they are wrapped
    around the plasmid origin while the returned sequence remains 5′→3′.
    """
    seq = seq.upper()
    n=len(seq)
    if not seq:
        raise ValueError("Cannot design a primer on an empty sequence.")
    direction = direction.lower()
    if direction not in {"forward", "reverse"}:
        raise ValueError("direction must be forward or reverse")

    best = None
    for offset in range(-search_radius, search_radius + 1):
        anchor = int(desired_position) + offset
        for length in range(min_len, max_len + 1):
            if circular:
                if direction=="forward":
                    raw_start=anchor
                    raw_end=raw_start+length
                    pseq=_circular_slice(seq,raw_start,length)
                else:
                    raw_end=anchor
                    raw_start=raw_end-length
                    pseq=reverse_complement(_circular_slice(seq,raw_start,length))
                start_mod=raw_start % n
                end_mod=raw_end % n
                display_end=n if end_mod==0 else end_mod
                wraps=(raw_start//n)!=(max(raw_start,raw_end-1)//n) or (start_mod>=display_end and length<n)
                candidate=(pseq,start_mod,display_end,wraps)
            else:
                linear = _linear_candidate(seq, anchor, length, direction)
                if linear is None:
                    continue
                pseq, start_mod, display_end = linear
                candidate=(pseq,start_mod,display_end,False)
            pseq,spos,epos,wraps=candidate
            tm = calc_tm(pseq)
            gc = gc_percent(pseq)
            score = abs(tm - target_tm) + max(0.0, abs(gc - 50.0) - 10.0) / 4.0
            score += abs(length - 20) * 0.15
            if pseq[-1] not in "GC":
                score += 0.7
            if best is None or score < best[0]:
                best = (score, pseq, spos, epos, tm, gc, wraps)
    if best is None:
        raise ValueError("Not enough sequence around the requested position to design a primer.")
    _, pseq, s, e, tm, gc, wraps = best
    return PrimerCandidate(name, pseq, direction, s, e, tm, gc, purpose, "", n, wraps)


def _amplicon_size(forward: PrimerCandidate, reverse: PrimerCandidate, template_length: int | None = None) -> int:
    if template_length:
        reverse_end = 0 if reverse.end == template_length else reverse.end
        size=(reverse_end-forward.start) % template_length
        return template_length if size==0 else size
    return max(0, reverse.end - forward.start)


def design_detection_primers(
    construct: str,
    left_junction: int,
    right_junction: int,
    vector_flank: int = 120,
    internal_amplicon_target: int = 500,
    circular: bool = False,
) -> dict:
    """Design two optional confirmation PCR strategies on a linearized construct.

    Set 1: vector-upstream forward + vector-downstream reverse (whole insert/junction check).
    Set 2: vector-upstream forward + insert-internal reverse (~500 bp junction check).
    """
    n = len(construct)
    left = max(0, min(int(left_junction), n))
    right = max(left, min(int(right_junction), n))
    d_for_position = left - vector_flank if circular else max(18, left - vector_flank)
    d_for = choose_primer_near(
        construct, d_for_position, "forward", "D-For",
        "Detection set 1/2: vector upstream of the 5′ insertion junction",
        circular=circular,
    )
    d_rev_position = right + vector_flank if circular else min(n, right + vector_flank)
    d_rev = choose_primer_near(
        construct, d_rev_position, "reverse", "D-Rev",
        "Detection set 1: vector downstream of the 3′ insertion junction",
        circular=circular,
    )
    set1 = {
        "name": "Detection set 1 — flanking construct",
        "forward": d_for,
        "reverse": d_rev,
        "amplicon_bp": _amplicon_size(d_for, d_rev, n if circular else None),
        "notes": "Confirms both junctions and the complete cloned insert in one PCR when the product size is practical.",
    }

    set2 = None
    insert_len = max(0, right - left)
    if insert_len >= 120:
        desired_reverse_end = left + max(120, internal_amplicon_target - vector_flank)
        desired_reverse_end = min(right - 10, desired_reverse_end)
        if desired_reverse_end > left + 80:
            d2_rev = choose_primer_near(
                construct, desired_reverse_end, "reverse", "D2-Rev",
                "Detection set 2: reverse primer inside the cloned insert",
                circular=circular,
            )
            set2 = {
                "name": "Detection set 2 — 5′ junction + insert-internal",
                "forward": PrimerCandidate(
                    "D2-For", d_for.sequence, d_for.direction, d_for.start, d_for.end,
                    d_for.tm, d_for.gc,
                    "Detection set 2: same vector-upstream binding region as D-For",
                ),
                "reverse": d2_rev,
                "amplicon_bp": _amplicon_size(d_for, d2_rev, n if circular else None),
                "notes": "A shorter junction-confirmation PCR targeted near ~500 bp where construct geometry permits.",
            }
    return {"set1": set1, "set2": set2}


def design_sanger_primers(
    construct: str,
    left_junction: int,
    right_junction: int,
    vector_offset: int = 150,
    walk_spacing: int = 600,
    long_insert_threshold: int = 900,
    circular: bool = False,
) -> dict:
    """Design a conservative Sanger primer walk around an inserted construct.

    For inserts <= threshold, vector-flanking forward and reverse primers are suggested.
    For longer inserts, additional internal forward primers are placed approximately
    every ``walk_spacing`` bases to maintain overlapping Sanger coverage.
    """
    n = len(construct)
    left = max(0, min(int(left_junction), n))
    right = max(left, min(int(right_junction), n))
    insert_len = right - left
    primers: list[PrimerCandidate] = []

    sf_position = left - vector_offset if circular else max(18, left - vector_offset)
    sf = choose_primer_near(
        construct, sf_position, "forward", "S-F01",
        "Sanger sequencing: vector upstream of the insert",
        circular=circular,
    )
    primers.append(sf)
    sr_position = right + vector_offset if circular else min(n, right + vector_offset)
    sr = choose_primer_near(
        construct, sr_position, "reverse", "S-R01",
        "Sanger sequencing: vector downstream of the insert",
        circular=circular,
    )

    if insert_len > long_insert_threshold:
        # The first upstream read has ~150 bp of vector before the insert; start the
        # internal walk ~450 bp into the insert and then move in ~600 bp steps.
        desired = left + max(300, walk_spacing - vector_offset)
        idx = 2
        while desired < right - 120:
            primers.append(choose_primer_near(
                construct, desired, "forward", f"S-F{idx:02d}",
                "Internal Sanger primer for primer-walking coverage",
                circular=circular,
            ))
            idx += 1
            desired += walk_spacing
    primers.append(sr)

    return {
        "primers": primers,
        "insert_bp": insert_len,
        "threshold_bp": long_insert_threshold,
        "walk_spacing_bp": walk_spacing,
        "vector_offset_bp": vector_offset,
        "flanking_only": insert_len <= long_insert_threshold,
    }


def primer_rows_for_export(
    cloning_rows: list[dict] | None = None,
    detection: dict | None = None,
    sequencing: dict | None = None,
) -> list[dict]:
    rows: list[dict] = []
    for row in cloning_rows or []:
        rows.append(dict(row))
    if detection:
        for key in ("set1", "set2"):
            ds = detection.get(key)
            if not ds:
                continue
            g = primer_annealing_guidance(ds["forward"].sequence, ds["reverse"].sequence)
            for primer in (ds["forward"], ds["reverse"]):
                rows.append({
                    "Primer ID": primer.name,
                    "Category": "Detection",
                    "Purpose": primer.purpose,
                    "Direction": primer.direction.title(),
                    "Sequence 5′→3′": primer.sequence,
                    "Gene/template annealing region": primer.sequence,
                    "Template position": primer.position_text,
                    "Annealing Tm (°C)": round(primer.tm, 2),
                    "GC (%)": round(primer.gc, 1),
                    "Taq start Ta (°C)": round(g["taq_start_c"], 1),
                    "Phusion HF start Ta (°C)": round(g["phusion_hf_start_c"], 1),
                    "Platinum SuperFi II Ta (°C)": 60.0,
                    "Expected product (bp)": ds["amplicon_bp"],
                    "Notes": ds["notes"],
                })
    if sequencing:
        for primer in sequencing.get("primers", []):
            rows.append({
                "Primer ID": primer.name,
                "Category": "Sequencing",
                "Purpose": primer.purpose,
                "Direction": primer.direction.title(),
                "Sequence 5′→3′": primer.sequence,
                "Template position": primer.position_text,
                "Annealing Tm (°C)": round(primer.tm, 2),
                "GC (%)": round(primer.gc, 1),
                "Expected product (bp)": "",
                "Notes": "Single-primer Sanger reaction; read length depends on chemistry and template quality.",
            })
    return rows


def build_primer_excel(primer_rows: list[dict], construct_summary: dict) -> bytes:
    """Build a formatted XLSX workbook for primer ordering and construct context."""
    import xlsxwriter

    out = BytesIO()
    with xlsxwriter.Workbook(out, {"in_memory": True}) as wb:
        header = wb.add_format({
            "bold": True, "font_color": "#FFFFFF", "bg_color": "#2F5597",
            "border": 1, "align": "center", "valign": "vcenter",
        })
        subheader = wb.add_format({"bold": True, "bg_color": "#D9EAF7", "border": 1})
        cell = wb.add_format({"border": 1, "valign": "top"})
        wrap = wb.add_format({"border": 1, "valign": "top", "text_wrap": True})
        dna = wb.add_format({"border": 1, "valign": "top", "font_name": "Courier New", "text_wrap": True})

        ws = wb.add_worksheet("Primers")
        columns = [
            "Primer ID", "Category", "Purpose", "Direction", "Sequence 5′→3′",
            "Ladder / clamp", "Restriction enzyme", "Restriction site",
            "Gene/template annealing region", "Template position", "Annealing Tm (°C)",
            "GC (%)", "Taq start Ta (°C)", "Phusion HF start Ta (°C)",
            "Platinum SuperFi II Ta (°C)", "Expected product (bp)", "Notes",
        ]
        for c, title in enumerate(columns):
            ws.write(0, c, title, header)
        for r, row in enumerate(primer_rows, start=1):
            for c, title in enumerate(columns):
                value = row.get(title, "")
                fmt = dna if title in {"Sequence 5′→3′", "Gene/template annealing region"} else (wrap if title in {"Purpose", "Notes"} else cell)
                ws.write(r, c, value, fmt)
        ws.freeze_panes(1, 0)
        ws.autofilter(0, 0, max(0, len(primer_rows)), len(columns) - 1)
        widths = [12, 12, 34, 11, 42, 16, 18, 18, 34, 18, 18, 10, 18, 21, 25, 21, 45]
        for c, width in enumerate(widths):
            ws.set_column(c, c, width)

        cs = wb.add_worksheet("Construct")
        cs.write(0, 0, "CloneOne construct / plasmid summary", header)
        cs.merge_range(0, 0, 0, 2, "CloneOne construct / plasmid summary", header)
        rr = 2
        for key, value in construct_summary.items():
            cs.write(rr, 0, str(key), subheader)
            cs.write(rr, 1, value if value is not None else "", dna if "sequence" in str(key).lower() else wrap)
            rr += 1
        cs.set_column(0, 0, 26)
        cs.set_column(1, 1, 90)
        cs.set_column(2, 2, 4)
    return out.getvalue()
