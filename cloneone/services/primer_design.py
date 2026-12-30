"""Stage 6 primer design, thermodynamic analysis and local specificity.

All design and search functions are Streamlit-independent. Primer and probe
coordinates are zero-based half-open internally and are exported with explicit
one-based inclusive labels. Specificity searches use only the submitted target
and optional user-provided background records; no remote database is queried.
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import asdict, dataclass
from enum import Enum

import xlsxwriter

from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
)
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.primer_tools import (
    design_sanger_primers,
    optimize_terminal_annealing_primers,
    suggest_ladder,
    validate_ladder,
)
from cloneone.legacy.restriction_tools import restriction_sites
from cloneone.legacy.sequence_utils import gc_percent, reverse_complement
from cloneone.services.primer3_runtime import primer3_module, primer3_version

PRIMER3_MANUAL_URL = "https://primer3.org/manual.html"
PRIMER3_PY_URL = "https://libnano.github.io/primer3-py/"
PRIMER_BLAST_PAPER_URL = "https://pmc.ncbi.nlm.nih.gov/articles/PMC3412702/"
MIQE_2_URL = "https://pubmed.ncbi.nlm.nih.gov/40272429/"
TAQMAN_GUIDE_URL = (
    "https://www.thermofisher.com/sa/en/home/technical-resources/technical-reference-library/"
    "real-time-digital-PCR-applications-support-center/taqman-primers-and-probes-support/"
    "taqman-primers-and-probes-support-getting-started.html"
)
ONT_AMPLICON_URL = (
    "https://nanoporetech.com/document/ligation-sequencing-gdna-pcr-barcoding-sqk-lsk114-with-exp"
)
PACBIO_AMPLICON_URL = "https://www.pacb.com/support/documentation/"

MIN_PRIMER_LENGTH = 18
MAX_PRIMER_LENGTH = 30
DEFAULT_PRIMER_TM = 60.0
MAX_DESIGN_TEMPLATE_BP = 200_000
MAX_SPECIFICITY_WORK_UNITS = 150_000_000
SIMILARITY_THRESHOLD = 0.79


class PrimerMode(str, Enum):
    DETECTION = "Detection primers"
    CLONING = "Cloning primers"
    QPCR = "qPCR primers"
    SEQUENCING = "Sequencing primers"


@dataclass(frozen=True)
class TargetRegion:
    start_0b: int
    end_0b: int

    @property
    def length(self) -> int:
        return self.end_0b - self.start_0b

    @property
    def display(self) -> str:
        return f"{self.start_0b + 1}–{self.end_0b}"


def _validate_document(document: SequenceDocument) -> None:
    if not isinstance(document, SequenceDocument):
        raise TypeError("Design Primers requires a SequenceDocument.")
    if document.molecule_type is not MoleculeType.DNA:
        raise ValueError("Design Primers accepts DNA input only.")
    if not document.is_valid:
        raise ValueError("The DNA input contains validation errors.")
    if not document.sequence:
        raise ValueError("The DNA sequence is empty.")


def validate_target_region(document: SequenceDocument, start_1b: int, end_1b: int) -> TargetRegion:
    _validate_document(document)
    start = int(start_1b) - 1
    end = int(end_1b)
    if not 0 <= start < end <= document.length:
        raise ValueError(
            f"Target coordinates must be within 1–{document.length} and start must not exceed end."
        )
    if end - start < MIN_PRIMER_LENGTH * 2 + 10:
        raise ValueError("The selected target region is too short for a primer pair.")
    if end - start > MAX_DESIGN_TEMPLATE_BP:
        raise ValueError(
            f"The selected design region is limited to {MAX_DESIGN_TEMPLATE_BP:,} bp. "
            "Select a smaller target interval; the optional background may remain larger."
        )
    return TargetRegion(start, end)


def adaptive_detection_range(target_length: int) -> tuple[int, int]:
    """Return the approved adjustable detection-amplicon default."""
    length = max(1, int(target_length))
    if length <= 250:
        lower = max(MIN_PRIMER_LENGTH * 2 + 10, min(length, 180))
        lower = min(lower, length)
        return lower, length
    if length < 500:
        return min(250, length), min(300, length)
    return min(400, length), min(500, length)


def _product_range(minimum: int, maximum: int, template_length: int) -> tuple[int, int]:
    lower = max(MIN_PRIMER_LENGTH * 2 + 10, min(int(minimum), template_length))
    upper = max(lower, min(int(maximum), template_length))
    if upper < MIN_PRIMER_LENGTH * 2 + 10:
        raise ValueError("The requested amplicon range is too short for two primers.")
    return lower, upper


def _thermo_result(result: object) -> dict:
    return {
        "structure_found": bool(getattr(result, "structure_found", False)),
        "tm_c": round(float(getattr(result, "tm", 0.0)), 3),
        "dg_cal_per_mol": round(float(getattr(result, "dg", 0.0)), 2),
        "dh_cal_per_mol": round(float(getattr(result, "dh", 0.0)), 2),
        "ds_cal_per_k_mol": round(float(getattr(result, "ds", 0.0)), 3),
    }


def _max_homopolymer(sequence: str) -> int:
    return max(
        (len(match.group(0)) for match in re.finditer(r"(A+|C+|G+|T+)", sequence)), default=0
    )


def _max_dinucleotide_repeat(sequence: str) -> int:
    best = 0
    for index in range(max(0, len(sequence) - 1)):
        motif = sequence[index : index + 2]
        repeats = 1
        cursor = index + 2
        while cursor + 2 <= len(sequence) and sequence[cursor : cursor + 2] == motif:
            repeats += 1
            cursor += 2
        best = max(best, repeats)
    return best


def _shannon_entropy(sequence: str) -> float:
    length = len(sequence)
    if not length:
        return 0.0
    return -sum(
        (sequence.count(base) / length) * math.log2(sequence.count(base) / length)
        for base in "ACGT"
        if sequence.count(base)
    )


from cloneone.services.primer_thermodynamics import (
    DEFAULT_CONDITIONS,
    calculate_tm,
    full_oligo_structures,
)


def oligo_metrics(sequence: str, *, partner: str = "", conditions=DEFAULT_CONDITIONS) -> dict:
    """Calculate Primer3 thermodynamics and transparent sequence heuristics."""
    seq = str(sequence or "").upper()
    if not seq or set(seq) - set("ACGT"):
        raise ValueError("Primer/probe thermodynamics require unambiguous A/C/G/T sequence.")
    structures=full_oligo_structures(seq,partner,conditions)
    hairpin=structures["hairpin"];homodimer=structures["homodimer"];heterodimer=structures["heterodimer"]
    terminal = seq[-5:]
    terminal_gc = sum(base in "GC" for base in terminal)
    entropy = _shannon_entropy(seq)
    warnings: list[str] = []
    if _max_homopolymer(seq) >= 5:
        warnings.append("Contains a homopolymer run of at least five bases.")
    if _max_dinucleotide_repeat(seq) >= 4:
        warnings.append("Contains at least four consecutive dinucleotide repeats.")
    if entropy < 1.45:
        warnings.append("Low sequence complexity may reduce reliable binding specificity.")
    if terminal_gc == 0:
        warnings.append("The last five 3′ bases contain no G/C base.")
    if terminal_gc >= 4:
        warnings.append(
            "The last five 3′ bases are strongly G/C-rich; review nonspecific priming risk."
        )
    if hairpin["structure_found"] and hairpin["tm_c"] >= 45:
        warnings.append("Primer3 predicts a hairpin with Tm at or above 45 °C.")
    if homodimer["structure_found"] and homodimer["tm_c"] >= 45:
        warnings.append("Primer3 predicts a homodimer with Tm at or above 45 °C.")
    if heterodimer and heterodimer["structure_found"] and heterodimer["tm_c"] >= 45:
        warnings.append("Primer3 predicts a pair heterodimer with Tm at or above 45 °C.")
    return {
        "length": len(seq),
        "tm_c": round(calculate_tm(seq,conditions), 3),
        "thermodynamic_conditions":structures["conditions"],"thermodynamic_method":structures["method"],
        "thermodynamic_version":structures["version"],"thermodynamic_scope":structures["scope"],
        "gc_percent": round(gc_percent(seq), 3),
        "hairpin": hairpin,
        "homodimer": homodimer,
        "heterodimer": heterodimer,
        "max_homopolymer": _max_homopolymer(seq),
        "max_dinucleotide_repeat": _max_dinucleotide_repeat(seq),
        "shannon_entropy_bits": round(entropy, 4),
        "three_prime_five_bases": terminal,
        "three_prime_gc_count": terminal_gc,
        "warnings": warnings,
    }


def _primer3_design(
    template: str,
    *,
    product_min: int,
    product_max: int,
    pick_probe: bool = False,
    target_tm: float = DEFAULT_PRIMER_TM,
) -> dict:
    product_min, product_max = _product_range(product_min, product_max, len(template))
    global_args = {
        "PRIMER_TASK": "generic",
        "PRIMER_SALT_MONOVALENT":DEFAULT_CONDITIONS.monovalent_mm,
        "PRIMER_SALT_DIVALENT":DEFAULT_CONDITIONS.divalent_mm,
        "PRIMER_DNTP_CONC":DEFAULT_CONDITIONS.dntp_mm,
        "PRIMER_DNA_CONC":DEFAULT_CONDITIONS.oligo_nm,
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 1 if pick_probe else 0,
        "PRIMER_PRODUCT_SIZE_RANGE": [[product_min, product_max]],
        "PRIMER_NUM_RETURN": 5,
        "PRIMER_MIN_SIZE": MIN_PRIMER_LENGTH,
        "PRIMER_OPT_SIZE": 20,
        "PRIMER_MAX_SIZE": 25,
        "PRIMER_MIN_TM": target_tm - 3,
        "PRIMER_OPT_TM": target_tm,
        "PRIMER_MAX_TM": target_tm + 3,
        "PRIMER_MIN_GC": 35.0,
        "PRIMER_MAX_GC": 65.0,
        "PRIMER_MAX_NS_ACCEPTED": 0,
        "PRIMER_MAX_POLY_X": 4,
        "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
        "PRIMER_EXPLAIN_FLAG": 1,
    }
    if pick_probe:
        global_args.update(
            {
                "PRIMER_INTERNAL_MIN_SIZE": 18,
                "PRIMER_INTERNAL_OPT_SIZE": 22,
                "PRIMER_INTERNAL_MAX_SIZE": 30,
                "PRIMER_INTERNAL_MIN_TM": target_tm + 4,
                "PRIMER_INTERNAL_OPT_TM": target_tm + 8,
                "PRIMER_INTERNAL_MAX_TM": target_tm + 12,
                "PRIMER_INTERNAL_MIN_GC": 30.0,
                "PRIMER_INTERNAL_MAX_GC": 80.0,
                "PRIMER_INTERNAL_MAX_POLY_X": 4,
            }
        )
    result = primer3_module().bindings.design_primers(
        {"SEQUENCE_ID": "cloneone_target", "SEQUENCE_TEMPLATE": template},
        global_args,
    )
    if int(result.get("PRIMER_PAIR_NUM_RETURNED", 0)) < 1:
        explanation = "; ".join(
            str(result.get(key, ""))
            for key in ("PRIMER_LEFT_EXPLAIN", "PRIMER_RIGHT_EXPLAIN", "PRIMER_PAIR_EXPLAIN")
            if result.get(key)
        )
        raise ValueError("Primer3 could not find a pair in the requested range. " + explanation)
    return result


def _primer_record(
    *,
    name: str,
    orientation: str,
    annealing_sequence: str,
    start_0b: int,
    end_0b: int,
    amplicon_size: int,
    amplicon_sequence: str,
    components: dict[str, str] | None = None,
    purpose: str = "",
) -> dict:
    components = dict(components or {"annealing_region": annealing_sequence})
    full_sequence = "".join(components.values()).upper()
    metrics = oligo_metrics(annealing_sequence)
    return {
        "name": name,
        "orientation": orientation,
        "purpose": purpose,
        "full_sequence": full_sequence,
        "annealing_sequence": annealing_sequence.upper(),
        "components": components,
        "complete_length": len(full_sequence),
        "annealing_length": len(annealing_sequence),
        "tm_c": metrics["tm_c"],
        "gc_percent": metrics["gc_percent"],
        "hairpin": metrics["hairpin"],
        "homodimer": metrics["homodimer"],
        "heterodimer": None,
        "sequence_checks": {
            key: metrics[key]
            for key in (
                "max_homopolymer",
                "max_dinucleotide_repeat",
                "shannon_entropy_bits",
                "three_prime_five_bases",
                "three_prime_gc_count",
            )
        },
        "target_start_0b": int(start_0b),
        "target_end_0b": int(end_0b),
        "target_coordinates_1b": f"{int(start_0b) + 1}–{int(end_0b)}",
        "amplicon_size": int(amplicon_size),
        "amplicon_sequence": amplicon_sequence,
        "warnings": list(metrics["warnings"]),
        "warning_status": "review" if metrics["warnings"] else "no automatic warning",
    }


def _pair_from_primer3(
    result: dict,
    template: str,
    *,
    coordinate_offset: int,
    prefix: str,
    purpose: str,
) -> tuple[list[dict], dict]:
    left_start, left_length = (int(value) for value in result["PRIMER_LEFT_0"])
    right_last, right_length = (int(value) for value in result["PRIMER_RIGHT_0"])
    right_start = right_last - right_length + 1
    amplicon_start = left_start
    amplicon_end = right_last + 1
    amplicon = template[amplicon_start:amplicon_end]
    product_size = int(result["PRIMER_PAIR_0_PRODUCT_SIZE"])
    forward = _primer_record(
        name=f"{prefix}-F",
        orientation="forward",
        annealing_sequence=str(result["PRIMER_LEFT_0_SEQUENCE"]),
        start_0b=coordinate_offset + left_start,
        end_0b=coordinate_offset + left_start + left_length,
        amplicon_size=product_size,
        amplicon_sequence=amplicon,
        purpose=purpose,
    )
    reverse = _primer_record(
        name=f"{prefix}-R",
        orientation="reverse",
        annealing_sequence=str(result["PRIMER_RIGHT_0_SEQUENCE"]),
        start_0b=coordinate_offset + right_start,
        end_0b=coordinate_offset + right_last + 1,
        amplicon_size=product_size,
        amplicon_sequence=amplicon,
        purpose=purpose,
    )
    heterodimer = _thermo_result(
        primer3_module().calc_heterodimer(
            forward["annealing_sequence"], reverse["annealing_sequence"]
        )
    )
    forward["heterodimer"] = heterodimer
    reverse["heterodimer"] = heterodimer
    if heterodimer["structure_found"] and heterodimer["tm_c"] >= 45:
        warning = "Primer3 predicts a pair heterodimer with Tm at or above 45 °C."
        forward["warnings"].append(warning)
        reverse["warnings"].append(warning)
        forward["warning_status"] = reverse["warning_status"] = "review"
    amplicon_row = {
        "name": f"{prefix} amplicon",
        "start_0b": coordinate_offset + amplicon_start,
        "end_0b": coordinate_offset + amplicon_end,
        "coordinates_1b": (
            f"{coordinate_offset + amplicon_start + 1}–{coordinate_offset + amplicon_end}"
        ),
        "size_bp": product_size,
        "sequence": amplicon,
        "primer3_pair_penalty": round(float(result.get("PRIMER_PAIR_0_PENALTY", 0.0)), 5),
        "primer3_pair_compl_any_tm": round(float(result.get("PRIMER_PAIR_0_COMPL_ANY_TH", 0.0)), 3),
        "primer3_pair_compl_end_tm": round(float(result.get("PRIMER_PAIR_0_COMPL_END_TH", 0.0)), 3),
    }
    return [forward, reverse], amplicon_row


def _reference_records() -> list[ReferenceRecord]:
    return [
        ReferenceRecord("primer3", "Primer3 manual", url=PRIMER3_MANUAL_URL),
        ReferenceRecord("primer3-py", "primer3-py documentation", url=PRIMER3_PY_URL),
        ReferenceRecord(
            "primer-blast",
            "Primer-BLAST: target-specific primer design and specificity checking",
            citation="Ye et al., BMC Bioinformatics 2012",
            doi="10.1186/1471-2105-13-134",
            url=PRIMER_BLAST_PAPER_URL,
        ),
    ]


def _base_evidence() -> list[EvidenceRecord]:
    return [
        EvidenceRecord(
            EvidenceKind.DIRECT_CALCULATION,
            "Primer sequences, coordinates, amplicons, Tm, GC and thermodynamic structures are calculated directly from the submitted DNA.",
            method=f"Primer3/primer3-py {primer3_version()}",
            source_id="primer3",
        ),
        EvidenceRecord(
            EvidenceKind.MOTIF_PREDICTION,
            "Repeat, low-complexity and 3′-composition warnings are transparent sequence heuristics and do not establish experimental failure.",
            method="Deterministic motif and composition checks",
            limitations="Experimental PCR optimization and validation remain required.",
        ),
    ]


def _envelope(
    document: SequenceDocument,
    mode: PrimerMode,
    region: TargetRegion,
    primers: list[dict],
    amplicons: list[dict],
    *,
    probes: list[dict] | None = None,
    settings: dict | None = None,
    warnings: list[str] | None = None,
    references: list[ReferenceRecord] | None = None,
) -> ResultEnvelope:
    return ResultEnvelope(
        tool_id="design_primers",
        method_version="2.14.2",
        input_ids=[document.record_id],
        settings={"mode": mode.value, "target_region": asdict(region), **(settings or {})},
        results={
            "sequence_name": document.name,
            "target_region": asdict(region) | {"coordinates_1b": region.display},
            "target_sequence": document.sequence[region.start_0b : region.end_0b],
            "primers": primers,
            "probes": probes or [],
            "amplicons": amplicons,
            "specificity": {},
        },
        warnings=list(warnings or [])
        + ["In-silico primer design requires experimental optimization and validation."],
        evidence=_base_evidence(),
        references=(references or _reference_records()),
        export_targets=["CSV"],
        handoff_targets=[
            "Find Restriction Sites & Map",
            "Illustrate Plasmid/Vector/Multiple CDS",
            "Cloning Workflow",
        ],
    )


def design_detection_primers(
    document: SequenceDocument,
    region: TargetRegion,
    *,
    product_min: int | None = None,
    product_max: int | None = None,
    target_tm: float = DEFAULT_PRIMER_TM,
) -> ResultEnvelope:
    template = document.sequence[region.start_0b : region.end_0b]
    default_min, default_max = adaptive_detection_range(region.length)
    lower = default_min if product_min is None else int(product_min)
    upper = default_max if product_max is None else int(product_max)
    design = _primer3_design(
        template,
        product_min=lower,
        product_max=upper,
        target_tm=target_tm,
    )
    primers, amplicon = _pair_from_primer3(
        design,
        template,
        coordinate_offset=region.start_0b,
        prefix="DET",
        purpose="Adaptive detection PCR",
    )
    return _envelope(
        document,
        PrimerMode.DETECTION,
        region,
        primers,
        [amplicon],
        settings={
            "product_size_range": [lower, upper],
            "adaptive_default_range": [default_min, default_max],
            "target_tm_c": target_tm,
            "primer3_explain": {
                key: design.get(key, "")
                for key in ("PRIMER_LEFT_EXPLAIN", "PRIMER_RIGHT_EXPLAIN", "PRIMER_PAIR_EXPLAIN")
            },
        },
    )


def _codon_control(
    sequence: str, start_control: str, stop_control: str
) -> tuple[str, str, str, list[str]]:
    target = sequence
    forward_added = ""
    reverse_added = ""
    warnings: list[str] = []
    if start_control == "Add ATG if absent" and not target.startswith("ATG"):
        forward_added = "ATG"
    elif start_control == "Remove existing ATG" and target.startswith("ATG"):
        target = target[3:]
        warnings.append(
            "The existing 5′ ATG was excluded from the annealing target by explicit request."
        )
    stop_codons = {"TAA", "TAG", "TGA"}
    if stop_control == "Add TAA if absent" and target[-3:] not in stop_codons:
        reverse_added = reverse_complement("TAA")
    elif stop_control == "Remove existing stop" and target[-3:] in stop_codons:
        target = target[:-3]
        warnings.append("The existing terminal stop codon was excluded by explicit request.")
    if len(target) < MIN_PRIMER_LENGTH:
        raise ValueError("Codon controls leave too little target sequence for cloning primers.")
    return target, forward_added, reverse_added, warnings


def screen_terminal_restriction_sites(
    document: SequenceDocument,
    region: TargetRegion,
    *,
    forward_enzyme: str | None = None,
    reverse_enzyme: str | None = None,
    start_control: str = "Preserve sequence",
    stop_control: str = "Preserve sequence",
) -> list[dict[str, object]]:
    """Screen optional terminal enzymes against the target and complete input.

    Target coordinates account for an explicitly removed start codon. Whole-
    input coordinates retain the submitted sequence topology. The returned
    rows are suitable for both the UI pre-screen and the result audit record.
    """
    _validate_document(document)
    if not isinstance(region, TargetRegion):
        raise TypeError("Restriction-site screening requires a validated target region.")
    if not 0 <= region.start_0b < region.end_0b <= document.length:
        raise ValueError("The target region is outside the submitted DNA sequence.")

    selected = (
        ("Forward", forward_enzyme),
        ("Reverse", reverse_enzyme),
    )
    for _, enzyme_name in selected:
        if enzyme_name and enzyme_name not in ENZYMES:
            raise ValueError(f"Unknown commercial restriction enzyme: {enzyme_name}")

    raw_target = document.sequence[region.start_0b : region.end_0b]
    target, _, _, _ = _codon_control(raw_target, start_control, stop_control)
    target_offset = region.start_0b + (
        3
        if raw_target.startswith("ATG") and start_control == "Remove existing ATG"
        else 0
    )
    circular = document.topology == "circular"
    rows: list[dict[str, object]] = []
    for terminal, enzyme_name in selected:
        if not enzyme_name:
            continue
        target_positions = [
            target_offset + position + 1
            for position in restriction_sites(target, enzyme_name)
        ]
        whole_positions = [
            position + 1
            for position in restriction_sites(
                document.sequence,
                enzyme_name,
                circular=circular,
            )
        ]
        if target_positions:
            status = "Internal target site — confirmation required"
        elif whole_positions:
            status = "No target site; site occurs elsewhere in input"
        else:
            status = "No internal site detected"
        rows.append(
            {
                "terminal": terminal,
                "enzyme": enzyme_name,
                "recognition_site": str(ENZYMES[enzyme_name]["site"]),
                "target_count": len(target_positions),
                "target_positions_1b": target_positions,
                "whole_sequence_count": len(whole_positions),
                "whole_sequence_positions_1b": whole_positions,
                "status": status,
            }
        )
    return rows


def design_cloning_primers(
    document: SequenceDocument,
    region: TargetRegion,
    *,
    forward_enzyme: str | None = None,
    reverse_enzyme: str | None = None,
    forward_protective: str = "",
    reverse_protective: str = "",
    forward_addition: str = "",
    reverse_addition: str = "",
    forward_linker: str = "",
    reverse_linker: str = "",
    start_control: str = "Preserve sequence",
    stop_control: str = "Preserve sequence",
    preserve_reading_frame: bool = True,
    confirm_internal_sites: bool = False,
    target_tm: float = DEFAULT_PRIMER_TM,
    min_annealing_length: int = 18,
    max_annealing_length: int = 28,
) -> ResultEnvelope:
    for enzyme_name in (forward_enzyme, reverse_enzyme):
        if enzyme_name and enzyme_name not in ENZYMES:
            raise ValueError(f"Unknown commercial restriction enzyme: {enzyme_name}")
    raw_target = document.sequence[region.start_0b : region.end_0b]
    target, forward_codon, reverse_codon, warnings = _codon_control(
        raw_target,
        start_control,
        stop_control,
    )
    terminal_screen = screen_terminal_restriction_sites(
        document,
        region,
        forward_enzyme=forward_enzyme,
        reverse_enzyme=reverse_enzyme,
        start_control=start_control,
        stop_control=stop_control,
    )
    conflicts = [row for row in terminal_screen if int(row["target_count"]) > 0]
    if conflicts and not confirm_internal_sites:
        details = "; ".join(
            f"{row['terminal']} {row['enzyme']} at "
            + ", ".join(str(position) for position in row["target_positions_1b"])
            for row in conflicts
        )
        raise ValueError(
            "Selected restriction enzyme(s) cut inside the cloning target: "
            f"{details}. Select another enzyme or explicitly confirm these internal sites."
        )
    forward_ann, reverse_ann = optimize_terminal_annealing_primers(
        target,
        target_tm=target_tm,
        min_len=min_annealing_length,
        max_len=max_annealing_length,
    )
    forward_site = str(ENZYMES[forward_enzyme]["site"]) if forward_enzyme else ""
    reverse_site = str(ENZYMES[reverse_enzyme]["site"]) if reverse_enzyme else ""
    if forward_site:
        forward_protective = (
            forward_protective
            or suggest_ladder(
                forward_site,
                [site for site in (reverse_site,) if site],
                forward_codon + forward_addition + forward_linker,
                forward_ann,
            )
        ).upper()
    else:
        if forward_protective:
            warnings.append(
                "Forward protective bases were ignored because no forward restriction site was selected."
            )
        forward_protective = ""
    if reverse_site:
        reverse_protective = (
            reverse_protective
            or suggest_ladder(
                reverse_site,
                [site for site in (forward_site,) if site],
                reverse_codon + reverse_addition + reverse_linker,
                reverse_ann,
            )
        ).upper()
    else:
        if reverse_protective:
            warnings.append(
                "Reverse protective bases were ignored because no reverse restriction site was selected."
            )
        reverse_protective = ""
    for label, value in {
        "forward protective bases": forward_protective,
        "reverse protective bases": reverse_protective,
        "forward 5′ addition": forward_addition,
        "reverse 5′ addition": reverse_addition,
        "forward linker": forward_linker,
        "reverse linker": reverse_linker,
    }.items():
        if set(value.upper()) - set("ACGT"):
            raise ValueError(f"{label.title()} must contain A/C/G/T only.")
    forward_ok, forward_ladder_warnings = (
        validate_ladder(
            forward_protective,
            forward_site,
            [site for site in (reverse_site,) if site],
            forward_codon + forward_addition + forward_linker,
            forward_ann,
        )
        if forward_site
        else (True, [])
    )
    reverse_ok, reverse_ladder_warnings = (
        validate_ladder(
            reverse_protective,
            reverse_site,
            [site for site in (forward_site,) if site],
            reverse_codon + reverse_addition + reverse_linker,
            reverse_ann,
        )
        if reverse_site
        else (True, [])
    )
    warnings.extend(forward_ladder_warnings + reverse_ladder_warnings)
    internal_sites = {
        str(row["enzyme"]): list(row["target_positions_1b"])
        for row in terminal_screen
    }
    if confirm_internal_sites:
        warned: set[tuple[str, tuple[int, ...]]] = set()
        for row in conflicts:
            enzyme_name = str(row["enzyme"])
            positions = tuple(int(value) for value in row["target_positions_1b"])
            signature = (enzyme_name, positions)
            if signature in warned:
                continue
            warned.add(signature)
            warnings.append(
                f"{enzyme_name} cuts inside the selected target at recognition-site start(s) "
                + ", ".join(str(position) for position in positions)
                + "; continuation was explicitly confirmed."
            )
    if preserve_reading_frame:
        for side, addition in (
            ("forward", forward_codon + forward_addition + forward_linker),
            ("reverse", reverse_codon + reverse_addition + reverse_linker),
        ):
            if len(addition) % 3:
                warnings.append(
                    f"The {side} user/codon/linker addition is not a multiple of three bases; "
                    "reading-frame preservation cannot be confirmed."
                )
        if (forward_codon or reverse_codon) and len(target) % 3:
            # Each addition is a whole number of codons, so the terminal codons stay in
            # frame with each other only when the target itself is codon-aligned.
            labels = [label for label, value in (("start", forward_codon), ("stop", reverse_codon)) if value]
            added = (
                "added start and stop codons cannot both be in frame"
                if len(labels) == 2
                else f"the added {labels[0]} codon cannot be in frame"
            )
            warnings.append(
                f"The annealing target is {len(target):,} bases, which is not a multiple of three, "
                f"so {added} with the rest of the construct. "
                "Adjust the target boundaries to whole codons before relying on this design."
            )
        if forward_site or reverse_site:
            warnings.append(
                "Restriction-site/scar reading frame depends on the destination-vector junction "
                "and must be verified in the assembled construct."
            )
    amplicon_sequence = target
    forward = _primer_record(
        name="CLN-F",
        orientation="forward",
        annealing_sequence=forward_ann,
        start_0b=region.start_0b
        + (3 if raw_target.startswith("ATG") and start_control == "Remove existing ATG" else 0),
        end_0b=region.start_0b
        + (3 if raw_target.startswith("ATG") and start_control == "Remove existing ATG" else 0)
        + len(forward_ann),
        amplicon_size=len(amplicon_sequence),
        amplicon_sequence=amplicon_sequence,
        components={
            "protective_bases": forward_protective,
            "restriction_site": forward_site,
            "codon_control": forward_codon,
            "custom_5_prime_addition": forward_addition.upper(),
            "linker": forward_linker.upper(),
            "annealing_region": forward_ann,
        },
        purpose="Forward cloning primer",
    )
    reverse = _primer_record(
        name="CLN-R",
        orientation="reverse",
        annealing_sequence=reverse_ann,
        start_0b=region.end_0b
        - len(reverse_ann)
        - (
            3
            if raw_target[-3:] in {"TAA", "TAG", "TGA"} and stop_control == "Remove existing stop"
            else 0
        ),
        end_0b=region.end_0b
        - (
            3
            if raw_target[-3:] in {"TAA", "TAG", "TGA"} and stop_control == "Remove existing stop"
            else 0
        ),
        amplicon_size=len(amplicon_sequence),
        amplicon_sequence=amplicon_sequence,
        components={
            "protective_bases": reverse_protective,
            "restriction_site": reverse_site,
            "codon_control": reverse_codon,
            "custom_5_prime_addition": reverse_addition.upper(),
            "linker": reverse_linker.upper(),
            "annealing_region": reverse_ann,
        },
        purpose="Reverse cloning primer",
    )
    heterodimer = _thermo_result(primer3_module().calc_heterodimer(forward_ann, reverse_ann))
    forward["heterodimer"] = reverse["heterodimer"] = heterodimer
    return _envelope(
        document,
        PrimerMode.CLONING,
        region,
        [forward, reverse],
        [
            {
                "name": "Cloning target",
                "start_0b": region.start_0b,
                "end_0b": region.end_0b,
                "coordinates_1b": region.display,
                "size_bp": len(amplicon_sequence),
                "sequence": amplicon_sequence,
            }
        ],
        settings={
            "forward_enzyme": forward_enzyme,
            "reverse_enzyme": reverse_enzyme,
            "internal_site_screen": internal_sites,
            "terminal_restriction_screen": terminal_screen,
            "internal_sites_confirmed": bool(confirm_internal_sites and conflicts),
            "forward_ladder_valid": forward_ok,
            "reverse_ladder_valid": reverse_ok,
            "start_control": start_control,
            "stop_control": stop_control,
            "preserve_reading_frame": preserve_reading_frame,
            "target_tm_c": target_tm,
            "annealing_length_range": [min_annealing_length, max_annealing_length],
        },
        warnings=warnings,
    )


def design_qpcr_primers(
    document: SequenceDocument,
    region: TargetRegion,
    *,
    product_min: int = 100,
    product_max: int = 150,
    target_tm: float = DEFAULT_PRIMER_TM,
    taqman_strategy: bool = False,
    reporter_dye: str = "FAM",
    quencher: str = "NFQ-MGB",
) -> ResultEnvelope:
    template = document.sequence[region.start_0b : region.end_0b]
    design = _primer3_design(
        template,
        product_min=product_min,
        product_max=product_max,
        pick_probe=taqman_strategy,
        target_tm=target_tm,
    )
    primers, amplicon = _pair_from_primer3(
        design,
        template,
        coordinate_offset=region.start_0b,
        prefix="qPCR",
        purpose="Quantitative PCR assay",
    )
    warnings: list[str] = []
    delta_tm = abs(primers[0]["tm_c"] - primers[1]["tm_c"])
    if delta_tm > 2.0:
        warnings.append(f"Primer-pair ΔTm is {delta_tm:.2f} °C; review assay optimization.")
    probes: list[dict] = []
    if taqman_strategy:
        if int(design.get("PRIMER_INTERNAL_NUM_RETURNED", 0)) < 1:
            raise ValueError("Primer3 found a qPCR pair but no internal TaqMan probe candidate.")
        probe_start, probe_length = (int(value) for value in design["PRIMER_INTERNAL_0"])
        probe_sequence = str(design["PRIMER_INTERNAL_0_SEQUENCE"])
        probe_metrics = oligo_metrics(probe_sequence)
        probes.append(
            {
                "name": "qPCR-PROBE",
                "sequence": probe_sequence,
                "labelled_sequence": f"5′-{reporter_dye}-{probe_sequence}-{quencher}-3′",
                "orientation": "plus-strand sequence; hybridizes to the minus strand",
                "reporter_dye": reporter_dye,
                "quencher": quencher,
                "start_0b": region.start_0b + probe_start,
                "end_0b": region.start_0b + probe_start + probe_length,
                "coordinates_1b": (
                    f"{region.start_0b + probe_start + 1}–{region.start_0b + probe_start + probe_length}"
                ),
                "amplicon_position_0b": probe_start - (amplicon["start_0b"] - region.start_0b),
                "tm_c": probe_metrics["tm_c"],
                "gc_percent": probe_metrics["gc_percent"],
                "hairpin": probe_metrics["hairpin"],
                "homodimer": probe_metrics["homodimer"],
                "sequence_checks": {
                    key: probe_metrics[key]
                    for key in (
                        "max_homopolymer",
                        "max_dinucleotide_repeat",
                        "shannon_entropy_bits",
                    )
                },
                "warnings": probe_metrics["warnings"],
            }
        )
    references = _reference_records() + [
        ReferenceRecord(
            "miqe-2",
            "MIQE 2.0 qPCR reporting and validation guidelines",
            citation="Bustin et al., Clinical Chemistry 2025",
            doi="10.1093/clinchem/hvaf043",
            url=MIQE_2_URL,
        ),
        ReferenceRecord(
            "taqman",
            "TaqMan primers and probes support — getting started",
            url=TAQMAN_GUIDE_URL,
        ),
    ]
    return _envelope(
        document,
        PrimerMode.QPCR,
        region,
        primers,
        [amplicon],
        probes=probes,
        settings={
            "product_size_range": list(_product_range(product_min, product_max, len(template))),
            "target_tm_c": target_tm,
            "primer_pair_delta_tm_c": round(delta_tm, 3),
            "taqman_strategy_only": taqman_strategy,
            "reporter_dye": reporter_dye if taqman_strategy else "",
            "quencher": quencher if taqman_strategy else "",
        },
        warnings=warnings,
        references=references,
    )


LONG_READ_PROFILES = {
    "Oxford Nanopore — amplicon/ligation": {
        "summary": "Design target-specific PCR primers; add current kit-specific PCR tails only when the exact verified tail is supplied.",
        "adapter_policy": "CloneOne does not guess Oxford Nanopore kit-tail sequences because kit protocols change.",
        "reference": ONT_AMPLICON_URL,
    },
    "PacBio HiFi — amplicon/SMRTbell": {
        "summary": "Design target-specific amplicon primers; indexing may occur during PCR or with indexed SMRTbell adapters depending on the selected workflow.",
        "adapter_policy": "CloneOne does not append SMRTbell/index sequences unless the user supplies the current verified sequence.",
        "reference": PACBIO_AMPLICON_URL,
    },
    "Other long-read workflow": {
        "summary": "Design a target-specific long-amplicon pair and use only user-supplied verified 5′ additions.",
        "adapter_policy": "Consult the current platform/library-kit protocol before ordering tailed primers.",
        "reference": "",
    },
}


def design_sequencing_primers(
    document: SequenceDocument,
    region: TargetRegion,
    *,
    workflow: str,
    upstream_context: int = 200,
    downstream_context: int = 200,
    platform: str = "Oxford Nanopore — amplicon/ligation",
    forward_addition: str = "",
    reverse_addition: str = "",
) -> ResultEnvelope:
    upstream_available = region.start_0b
    downstream_available = document.length - region.end_0b
    warnings: list[str] = []
    if upstream_available < upstream_context:
        warnings.append(
            f"Only {upstream_available} bp upstream context is available; {upstream_context} bp was requested."
        )
    if downstream_available < downstream_context:
        warnings.append(
            f"Only {downstream_available} bp downstream context is available; {downstream_context} bp was requested."
        )
    context_start = max(0, region.start_0b - upstream_context)
    context_end = min(document.length, region.end_0b + downstream_context)
    primers: list[dict] = []
    amplicons: list[dict] = []
    settings = {
        "workflow": workflow,
        "upstream_context_requested_bp": upstream_context,
        "downstream_context_requested_bp": downstream_context,
        "context_interval_0b": [context_start, context_end],
    }
    references = _reference_records()
    if workflow == "Sanger sequencing":
        design = design_sanger_primers(
            document.sequence,
            region.start_0b,
            region.end_0b,
            vector_offset=min(upstream_context, downstream_context),
            walk_spacing=550,
            long_insert_threshold=700,
            circular=document.topology == "circular",
        )
        for candidate in design["primers"]:
            direction = candidate.direction
            if direction == "forward":
                coverage_start = candidate.end
                coverage_end = min(document.length, candidate.end + 700)
            else:
                coverage_start = max(0, candidate.start - 700)
                coverage_end = candidate.start
            primers.append(
                _primer_record(
                    name=candidate.name,
                    orientation=direction,
                    annealing_sequence=candidate.sequence,
                    start_0b=candidate.start,
                    end_0b=candidate.end,
                    amplicon_size=0,
                    amplicon_sequence="",
                    purpose=candidate.purpose,
                )
                | {
                    "expected_coverage_1b": f"{coverage_start + 1}–{coverage_end}",
                    "preferred_read_coverage_bp": "500–700 (not an absolute maximum)",
                }
            )
        coverage_intervals = sorted(
            (
                int(primer["expected_coverage_1b"].split("–")[0]) - 1,
                int(primer["expected_coverage_1b"].split("–")[1]),
            )
            for primer in primers
        )
        gaps: list[tuple[int, int]] = []
        overlaps: list[tuple[int, int]] = []
        cursor = region.start_0b
        for start, end in coverage_intervals:
            start = max(start, region.start_0b)
            end = min(end, region.end_0b)
            if end <= start:
                continue
            if start > cursor:
                gaps.append((cursor, start))
            elif start < cursor:
                overlaps.append((start, min(cursor, end)))
            cursor = max(cursor, end)
        if cursor < region.end_0b:
            gaps.append((cursor, region.end_0b))
        settings.update(
            {
                "preferred_read_coverage_bp": [500, 700],
                "coverage_gaps_0b": gaps,
                "coverage_overlaps_0b": overlaps,
            }
        )
        if gaps:
            warnings.append(
                "The predicted Sanger coverage contains gaps; add or reposition primers."
            )
    else:
        if platform not in LONG_READ_PROFILES:
            raise ValueError(f"Unknown long-read platform/workflow: {platform}")
        for label, addition in (
            ("forward 5′ addition", forward_addition),
            ("reverse 5′ addition", reverse_addition),
        ):
            if set(addition.upper()) - set("ACGT"):
                raise ValueError(f"{label.title()} must contain A/C/G/T only.")
        context_template = document.sequence[context_start:context_end]
        forward_ann, reverse_ann = optimize_terminal_annealing_primers(
            context_template,
            target_tm=60.0,
            min_len=20,
            max_len=30,
        )
        amplicon = context_template
        primers = [
            _primer_record(
                name="LR-F",
                orientation="forward",
                annealing_sequence=forward_ann,
                start_0b=context_start,
                end_0b=context_start + len(forward_ann),
                amplicon_size=len(amplicon),
                amplicon_sequence=amplicon,
                components={
                    "user_verified_5_prime_addition": forward_addition.upper(),
                    "annealing_region": forward_ann,
                },
                purpose=f"Long-read amplicon forward primer — {platform}",
            ),
            _primer_record(
                name="LR-R",
                orientation="reverse",
                annealing_sequence=reverse_ann,
                start_0b=context_end - len(reverse_ann),
                end_0b=context_end,
                amplicon_size=len(amplicon),
                amplicon_sequence=amplicon,
                components={
                    "user_verified_5_prime_addition": reverse_addition.upper(),
                    "annealing_region": reverse_ann,
                },
                purpose=f"Long-read amplicon reverse primer — {platform}",
            ),
        ]
        heterodimer = _thermo_result(
            primer3_module().calc_heterodimer(
                primers[0]["annealing_sequence"], primers[1]["annealing_sequence"]
            )
        )
        primers[0]["heterodimer"] = primers[1]["heterodimer"] = heterodimer
        amplicons = [
            {
                "name": "Long-read amplicon",
                "start_0b": context_start,
                "end_0b": context_end,
                "coordinates_1b": f"{context_start + 1}–{context_end}",
                "size_bp": len(amplicon),
                "sequence": amplicon,
            }
        ]
        profile = LONG_READ_PROFILES[platform]
        settings.update({"platform": platform, "platform_profile": profile})
        warnings.append(profile["adapter_policy"])
        if profile["reference"]:
            references.append(
                ReferenceRecord(
                    f"long-read-{platform.split()[0].lower()}",
                    f"Current {platform} workflow documentation",
                    url=profile["reference"],
                )
            )
    return _envelope(
        document,
        PrimerMode.SEQUENCING,
        region,
        primers,
        amplicons,
        settings=settings,
        warnings=warnings,
        references=references,
    )


def _seed_candidates(sequence: str, query: str, max_mismatches: int) -> set[int]:
    """Find Hamming candidates using the pigeonhole principle and C-level str.find."""
    chunks = max_mismatches + 1
    base = len(query) // chunks
    remainder = len(query) % chunks
    candidates: set[int] = set()
    offset = 0
    for chunk_index in range(chunks):
        width = base + (1 if chunk_index < remainder else 0)
        seed = query[offset : offset + width]
        cursor = sequence.find(seed)
        while cursor >= 0:
            start = cursor - offset
            if 0 <= start <= len(sequence) - len(query):
                candidates.add(start)
            cursor = sequence.find(seed, cursor + 1)
        offset += width
    return candidates


def find_binding_sites(
    sequence: str,
    primer_sequence: str,
    *,
    record_name: str,
    primer_name: str,
    similarity_threshold: float = SIMILARITY_THRESHOLD,
) -> list[dict]:
    """Search one record on both strands with explicit mismatch positions."""
    template = str(sequence or "").upper()
    query = str(primer_sequence or "").upper()
    if not query or set(query) - set("ACGT"):
        raise ValueError("Specificity search requires unambiguous A/C/G/T primers.")
    if set(template) - set("ACGTRYSWKMBDHVN"):
        raise ValueError("Background records must contain valid IUPAC DNA symbols.")
    max_mismatches = max(0, math.ceil(len(query) * (1 - similarity_threshold)) - 1)
    sites: list[dict] = []
    for search_query, strand, extension in (
        (query, "+", "rightward"),
        (reverse_complement(query), "−", "leftward"),
    ):
        for start in sorted(_seed_candidates(template, search_query, max_mismatches)):
            window = template[start : start + len(query)]
            mismatches = [
                index + 1
                for index, (expected, observed) in enumerate(zip(search_query, window, strict=True))
                if expected != observed
            ]
            identity = (len(query) - len(mismatches)) / len(query)
            if identity <= similarity_threshold:
                continue
            if strand == "−":
                mismatch_primer_positions = [len(query) - position + 1 for position in mismatches]
            else:
                mismatch_primer_positions = mismatches
            three_prime = [
                position for position in mismatch_primer_positions if position > len(query) - 5
            ]
            risk_score = max(
                0.0,
                identity * 100
                - len(three_prime) * 12
                - (len(mismatch_primer_positions) - len(three_prime)) * 2,
            )
            sites.append(
                {
                    "record": record_name,
                    "primer": primer_name,
                    "start_0b": start,
                    "end_0b": start + len(query),
                    "coordinates_1b": f"{start + 1}–{start + len(query)}",
                    "strand": strand,
                    "extension_direction": extension,
                    "identity_percent": round(identity * 100, 2),
                    "mismatch_count": len(mismatch_primer_positions),
                    "mismatch_positions_from_primer_5_prime": sorted(mismatch_primer_positions),
                    "three_prime_mismatch_positions": sorted(three_prime),
                    "risk_score": round(risk_score, 2),
                    "matched_sequence": window,
                }
            )
    return sorted(sites, key=lambda row: (-row["risk_score"], row["record"], row["start_0b"]))


def _expected_site(primer: dict, site: dict, document: SequenceDocument) -> bool:
    if site["record"] != document.name:
        return False
    expected_start = int(primer["target_start_0b"])
    expected_end = int(primer["target_end_0b"])
    return site["start_0b"] == expected_start and site["end_0b"] == expected_end


def _unintended_products(
    sites_by_primer: dict[str, list[dict]],
    primers: list[dict],
    *,
    max_product_size: int,
) -> list[dict]:
    forward_names = {primer["name"] for primer in primers if primer["orientation"] == "forward"}
    reverse_names = {primer["name"] for primer in primers if primer["orientation"] == "reverse"}
    products: list[dict] = []
    for forward_name in forward_names:
        for reverse_name in reverse_names:
            for forward in sites_by_primer.get(forward_name, []):
                if forward["extension_direction"] != "rightward":
                    continue
                for reverse in sites_by_primer.get(reverse_name, []):
                    if (
                        reverse["extension_direction"] != "leftward"
                        or reverse["record"] != forward["record"]
                    ):
                        continue
                    if reverse["end_0b"] <= forward["start_0b"]:
                        continue
                    product_size = reverse["end_0b"] - forward["start_0b"]
                    if product_size > max_product_size:
                        continue
                    products.append(
                        {
                            "record": forward["record"],
                            "forward_primer": forward_name,
                            "reverse_primer": reverse_name,
                            "start_0b": forward["start_0b"],
                            "end_0b": reverse["end_0b"],
                            "coordinates_1b": f"{forward['start_0b'] + 1}–{reverse['end_0b']}",
                            "predicted_size_bp": product_size,
                            "forward_identity_percent": forward["identity_percent"],
                            "reverse_identity_percent": reverse["identity_percent"],
                            "forward_three_prime_mismatches": len(
                                forward["three_prime_mismatch_positions"]
                            ),
                            "reverse_three_prime_mismatches": len(
                                reverse["three_prime_mismatch_positions"]
                            ),
                            "risk_label": (
                                "higher-priority plausible product"
                                if not forward["three_prime_mismatch_positions"]
                                and not reverse["three_prime_mismatch_positions"]
                                else "plausible product with 3′ mismatch penalty"
                            ),
                        }
                    )
    return sorted(products, key=lambda row: (row["record"], row["predicted_size_bp"]))


def analyze_local_specificity(
    envelope: ResultEnvelope,
    target_document: SequenceDocument,
    background_documents: Iterable[SequenceDocument] = (),
    *,
    max_unintended_product_size: int = 5_000,
) -> dict:
    """Search target first, then optional submitted backgrounds, without remote claims."""
    backgrounds = list(background_documents)
    primers = [
        primer
        for primer in envelope.results.get("primers", [])
        if primer.get("orientation") in {"forward", "reverse"}
    ]
    records = [("target", target_document, target_document.name)] + [
        ("background", document, f"{document.name} [background {index}]")
        for index, document in enumerate(backgrounds, start=1)
    ]
    work_units = sum(document.length for _, document, _ in records) * max(1, len(primers))
    if work_units > MAX_SPECIFICITY_WORK_UNITS:
        raise ValueError(
            "This local specificity request is too large for the public session limit. "
            "Use a smaller background FASTA or fewer sequencing primers."
        )
    sites_by_scope: dict[str, list[dict]] = defaultdict(list)
    sites_by_primer: dict[str, list[dict]] = defaultdict(list)
    for scope, document, record_name in records:
        _validate_document(document)
        for primer in primers:
            sites = find_binding_sites(
                document.sequence,
                primer["annealing_sequence"],
                record_name=record_name,
                primer_name=primer["name"],
            )
            for site in sites:
                site["scope"] = scope
                site["expected_target_site"] = scope == "target" and _expected_site(
                    primer, site, target_document
                )
                sites_by_scope[scope].append(site)
                sites_by_primer[primer["name"]].append(site)
    alternative_target_sites = [
        site for site in sites_by_scope["target"] if not site["expected_target_site"]
    ]
    background_sites = list(sites_by_scope["background"])
    all_products = _unintended_products(
        sites_by_primer,
        primers,
        max_product_size=max_unintended_product_size,
    )
    expected_amplicons = {
        (amplicon["start_0b"], amplicon["end_0b"])
        for amplicon in envelope.results.get("amplicons", [])
        if "start_0b" in amplicon and "end_0b" in amplicon
    }
    unintended_products = [
        product
        for product in all_products
        if product["record"] != target_document.name
        or (product["start_0b"], product["end_0b"]) not in expected_amplicons
    ]
    has_background = bool(backgrounds)
    target_statement = (
        "No relevant off-target binding site was found within the provided target sequence."
        if not alternative_target_sites
        else f"{len(alternative_target_sites)} alternative target-sequence binding site(s) exceeded 79% identity."
    )
    background_statement = (
        f"Local specificity searched {len(backgrounds)} submitted background record(s); "
        f"{len(background_sites)} individual alternative site(s) and {len([p for p in unintended_products if p['record'] != target_document.name])} plausible unintended product(s) were reported."
        if has_background
        else "No genome/background FASTA was supplied; genome-wide specificity was not assessed."
    )
    result = {
        "similarity_threshold_percent": 79.0,
        "target_statement": target_statement,
        "background_statement": background_statement,
        "target_alternative_sites": alternative_target_sites,
        "background_sites": background_sites,
        "unintended_products": unintended_products,
        "background_record_count": len(backgrounds),
        "max_unintended_product_size": max_unintended_product_size,
        "method_note": (
            "Both strands were searched with mismatch positions mapped from each primer's 5′ end. "
            "Risk prioritization weights 3′ mismatches and requires facing primer sites for a predicted product."
        ),
    }
    envelope.results["specificity"] = result
    envelope.evidence.append(
        EvidenceRecord(
            EvidenceKind.DIRECT_CALCULATION,
            "Individual local binding sites and facing primer-pair products were calculated only against submitted sequences.",
            method="Indexed both-strand Hamming search; >79% identity; explicit 3′ mismatch weighting",
            source_id="cloneone-local-specificity",
            limitations="This local search is not equivalent to NCBI Primer-BLAST or a complete current genome database search.",
        )
    )
    return result


def off_target_site_rows(envelope: ResultEnvelope) -> list[dict]:
    """Every alternative binding site the local search found, worst risk first.

    The target itself is searched as well as any background record, so a
    primer that binds a second place in the very sequence it was designed on
    is reported even when no genome was supplied.
    """

    specificity = envelope.results.get("specificity") or {}
    sites = list(specificity.get("target_alternative_sites") or []) + list(
        specificity.get("background_sites") or []
    )
    return [
        {
            "Primer": site["primer"],
            "Found in": site["record"],
            "Searched": "Target sequence" if site.get("scope") == "target" else "Background record",
            "Coordinates (1-based)": site["coordinates_1b"],
            "Strand": site["strand"],
            "Identity (%)": site["identity_percent"],
            "Mismatches": site["mismatch_count"],
            "Mismatch positions from 5′": ", ".join(
                str(position) for position in site["mismatch_positions_from_primer_5_prime"]
            ),
            "3′ mismatches": len(site["three_prime_mismatch_positions"]),
            "Risk score": site["risk_score"],
            "Matched sequence": site["matched_sequence"],
        }
        for site in sorted(sites, key=lambda row: -row["risk_score"])
    ]


def unintended_product_rows(envelope: ResultEnvelope) -> list[dict]:
    """The products a facing pair of off-target sites could give."""

    specificity = envelope.results.get("specificity") or {}
    return [
        {
            "Found in": product["record"],
            "Forward primer": product["forward_primer"],
            "Reverse primer": product["reverse_primer"],
            "Coordinates (1-based)": product["coordinates_1b"],
            "Predicted size (bp)": product["predicted_size_bp"],
            "Forward identity (%)": product["forward_identity_percent"],
            "Reverse identity (%)": product["reverse_identity_percent"],
            "3′ mismatches (fwd/rev)": (
                f"{product['forward_three_prime_mismatches']}/"
                f"{product['reverse_three_prime_mismatches']}"
            ),
            "Assessment": product["risk_label"],
        }
        for product in specificity.get("unintended_products") or []
    ]


def _primer_template_export_fields(
    primer: dict,
    document: SequenceDocument | None,
) -> dict[str, str]:
    """Return one machine-readable template view for a primer export row.

    A primer oligo is reported once in its own 5′→3′ orientation.  The template
    match is reported separately in template 5′→3′ orientation so a reverse
    primer can be checked without presenting a duplicate "complement primer".
    Bracket markers are deliberately plain text because CSV has no colour model.
    """
    if document is None:
        return {
            "Template binding region 5′→3′": "",
            "Primer match on template 5′→3′": "",
            "Template sequence with labeled primer region": "",
        }
    start = max(0, int(primer.get("target_start_0b", 0)))
    end = min(document.length, int(primer.get("target_end_0b", 0)))
    if end <= start:
        return {
            "Template binding region 5′→3′": "",
            "Primer match on template 5′→3′": "",
            "Template sequence with labeled primer region": "",
        }
    template_region = document.sequence[start:end]
    orientation = str(primer.get("orientation", "")).casefold()
    primer_match = (
        reverse_complement(str(primer.get("annealing_sequence", "")))
        if orientation == "reverse"
        else str(primer.get("annealing_sequence", ""))
    )
    marker = "FORWARD_PRIMER" if orientation == "forward" else "REVERSE_PRIMER"
    marked = (
        document.sequence[:start]
        + f"[{marker}]"
        + template_region
        + f"[/{marker}]"
        + document.sequence[end:]
    )
    return {
        "Template binding region 5′→3′": template_region,
        "Primer match on template 5′→3′": primer_match,
        "Template sequence with labeled primer region": marked,
    }


def primer_rows(
    envelope: ResultEnvelope,
    document: SequenceDocument | None = None,
) -> list[dict]:
    rows: list[dict] = []
    specificity = envelope.results.get("specificity") or {}
    sites = specificity.get("target_alternative_sites", []) + specificity.get(
        "background_sites", []
    )
    for primer in envelope.results.get("primers", []):
        primer_sites = [site for site in sites if site["primer"] == primer["name"]]
        row = {
                "Primer name": primer["name"],
                "Orientation": (
                    "Forward primer" if primer["orientation"] == "forward" else "Reverse primer"
                ),
                "Primer sequence 5′→3′": primer["full_sequence"],
                "Complete sequence 5′→3′": primer["full_sequence"],
                "Annealing sequence 5′→3′": primer["annealing_sequence"],
                "Complete length": primer["complete_length"],
                "Annealing length": primer["annealing_length"],
                "GC (%)": primer["gc_percent"],
                "Tm (°C)": primer["tm_c"],
                "Hairpin Tm (°C)": primer["hairpin"]["tm_c"],
                "Homodimer Tm (°C)": primer["homodimer"]["tm_c"],
                "Heterodimer Tm (°C)": (
                    primer["heterodimer"]["tm_c"] if primer.get("heterodimer") else ""
                ),
                "Target coordinates": primer["target_coordinates_1b"],
                "Amplicon size": primer["amplicon_size"],
                "Amplicon sequence": primer["amplicon_sequence"],
                "Tails / added components": " | ".join(
                    f"{key}: {value}"
                    for key, value in primer["components"].items()
                    if key != "annealing_region" and value
                ),
                "Warning status": primer["warning_status"],
                "Warnings": "; ".join(primer["warnings"]),
                "Off-target result": (
                    f"{len(primer_sites)} alternative local site(s)"
                    if primer_sites
                    else "No alternative local site above threshold"
                ),
            }
        row.update(_primer_template_export_fields(primer, document))
        rows.append(row)
    return rows


def primer_csv(envelope: ResultEnvelope, document: SequenceDocument | None = None) -> str:
    rows = primer_rows(envelope, document)
    output = io.StringIO()
    if not rows:
        return ""
    writer = csv.DictWriter(output, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def primer_fasta(envelope: ResultEnvelope) -> str:
    lines: list[str] = []
    for primer in envelope.results.get("primers", []):
        lines.extend(
            [
                f">{primer['name']} orientation={primer['orientation']} target={primer['target_coordinates_1b']}",
                primer["full_sequence"],
            ]
        )
    for probe in envelope.results.get("probes", []):
        lines.extend(
            [
                f">{probe['name']} reporter={probe['reporter_dye']} quencher={probe['quencher']}",
                probe["sequence"],
            ]
        )
    return "\n".join(lines) + "\n"


def envelope_json(envelope: ResultEnvelope) -> str:
    return json.dumps(envelope.to_dict(), indent=2, sort_keys=True) + "\n"


def _write_table_sheet(workbook, name: str, rows: list[dict], header_format, cell_format) -> None:
    worksheet = workbook.add_worksheet(name[:31])
    if not rows:
        worksheet.write(0, 0, "No rows", cell_format)
        return
    columns = list(dict.fromkeys(key for row in rows for key in row))
    for column, title in enumerate(columns):
        worksheet.write(0, column, title, header_format)
    for row_index, row in enumerate(rows, start=1):
        for column, title in enumerate(columns):
            value = row.get(title, "")
            if isinstance(value, (dict, list, tuple)):
                value = json.dumps(value, sort_keys=True)
            worksheet.write(row_index, column, value, cell_format)
    worksheet.freeze_panes(1, 0)
    worksheet.autofilter(0, 0, len(rows), len(columns) - 1)
    for column, title in enumerate(columns):
        width = min(60, max(12, len(title) + 2, *(len(str(row.get(title, ""))) for row in rows)))
        worksheet.set_column(column, column, width)


def build_primer_workbook(envelope: ResultEnvelope, document: SequenceDocument) -> bytes:
    """Create the approved multi-sheet Stage 6 Excel export."""
    output = io.BytesIO()
    with xlsxwriter.Workbook(output, {"in_memory": True}) as workbook:
        header = workbook.add_format(
            {"bold": True, "font_color": "#FFFFFF", "bg_color": "#2F5597", "border": 1}
        )
        cell = workbook.add_format({"border": 1, "valign": "top", "text_wrap": True})
        dna = workbook.add_format(
            {"border": 1, "valign": "top", "text_wrap": True, "font_name": "Courier New"}
        )
        input_sheet = workbook.add_worksheet("Input")
        input_rows = [
            ("Sequence name", document.name),
            ("Source file", document.source.filename),
            ("Source format", document.source.format),
            ("Source SHA-256", document.source.sha256),
            ("Topology", document.topology),
            ("Original input sequence", document.sequence),
        ]
        for row, (label, value) in enumerate(input_rows):
            input_sheet.write(row, 0, label, header)
            input_sheet.write(row, 1, value, dna if "sequence" in label.lower() else cell)
        input_sheet.set_column(0, 0, 30)
        input_sheet.set_column(1, 1, 100)
        _write_table_sheet(
            workbook,
            "Target",
            [
                {
                    "Sequence name": document.name,
                    "Coordinates (1-based inclusive)": envelope.results["target_region"][
                        "coordinates_1b"
                    ],
                    "Length (bp)": len(envelope.results["target_sequence"]),
                    "Target sequence": envelope.results["target_sequence"],
                }
            ],
            header,
            dna,
        )
        _write_table_sheet(workbook, "Primers", primer_rows(envelope), header, cell)
        if envelope.results.get("probes"):
            _write_table_sheet(workbook, "Probes", envelope.results["probes"], header, cell)
        _write_table_sheet(
            workbook, "Amplicons", envelope.results.get("amplicons", []), header, cell
        )
        specificity = envelope.results.get("specificity") or {}
        off_target_rows = (
            specificity.get("target_alternative_sites", [])
            + specificity.get("background_sites", [])
            + specificity.get("unintended_products", [])
        )
        _write_table_sheet(workbook, "Off-targets", off_target_rows, header, cell)
        _write_table_sheet(
            workbook,
            "Settings",
            [{"Setting": key, "Value": value} for key, value in envelope.settings.items()],
            header,
            cell,
        )
        _write_table_sheet(
            workbook,
            "Warnings",
            [{"Warning": warning} for warning in envelope.warnings]
            + [
                {"Warning": warning}
                for primer in envelope.results.get("primers", [])
                for warning in primer.get("warnings", [])
            ],
            header,
            cell,
        )
        method_rows = [
            {
                "Evidence category": evidence.kind.value,
                "Statement": evidence.statement,
                "Method": evidence.method,
                "Limitations": evidence.limitations,
                "Source ID": evidence.source_id,
            }
            for evidence in envelope.evidence
        ] + [
            {
                "Evidence category": "reference",
                "Statement": reference.title,
                "Method": reference.citation,
                "Limitations": "",
                "Source ID": reference.url,
            }
            for reference in envelope.references
        ]
        _write_table_sheet(workbook, "Methods", method_rows, header, cell)
    return output.getvalue()


def terminal_screen_rows(screen_rows: list[dict]) -> list[dict]:
    """The terminal restriction-site pre-screen as the tools show it."""
    return [
        {
            "Primer end": row["terminal"],
            "Enzyme": row["enzyme"],
            "Recognition site": row["recognition_site"],
            "Target sites": row["target_count"],
            "Target positions (1-based)": ", ".join(
                str(value) for value in row["target_positions_1b"]
            )
            or "None",
            "Whole-input sites": row["whole_sequence_count"],
            "Whole-input positions (1-based)": ", ".join(
                str(value) for value in row["whole_sequence_positions_1b"]
            )
            or "None",
            "Status": row["status"],
        }
        for row in screen_rows
    ]


# -- the Suggested Cloning Primers stage ----------------------------------
#
# No Streamlit and no Qt: the workbench page and CloneOne for Mac both call
# these, so the exported files and the wording cannot drift.

PRIMER_PURPOSES = (
    "Detection primers",
    "Sanger sequencing primers",
    "Restriction cloning primers",
)
PRIMER_STAGE_NOTE = (
    "Sequence and annotations remain in this session only. In-silico result—experimental "
    "validation is recommended."
)
TRANSFERRED_PRIMER_NOTE = (
    "These rows preserve upstream workflow provenance. Use the shared design controls below for "
    "Primer3 thermodynamics, amplicon sequence and standardized exports."
)
NO_CONSTRUCT = (
    "Complete Final Construct Validation first, or return there and load a construct directly."
)
CONSTRUCT_CHANGED = "The final construct changed. Design the suggested primers again."


def safe_primer_name(value: str) -> str:
    """A file-safe stem for the primer exports."""

    return (
        "".join(
            character if character.isalnum() or character in "-_" else "_" for character in value
        )
        or "final_construct"
    )


def construct_document(construct, *, name: str, topology: str, cloning_method: str):
    """The validated construct as a document the primer services can design on."""

    import hashlib

    from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance

    sequence = str(construct.sequence).upper()
    return SequenceDocument(
        name=name,
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        topology=topology,
        source=SourceProvenance(
            method="Final Construct Validation handoff",
            format=str((construct.metadata or {}).get("source_format", "CloneOne construct")),
            sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest(),
            size_bytes=len(sequence),
            metadata={
                "cloning_method": cloning_method,
                "workflow_provenance": dict(construct.metadata or {}),
            },
        ),
        features=[dict(feature) for feature in (construct.features or [])],
        annotations={"cloning_method": cloning_method},
    )


def design_primers_for_purpose(document, region, purpose: str, settings: dict):
    """Run the primer design the chosen purpose asks for."""

    if purpose == "Detection primers":
        return design_detection_primers(document, region, **settings)
    if purpose == "Sanger sequencing primers":
        return design_sequencing_primers(document, region, workflow="Sanger sequencing", **settings)
    return design_cloning_primers(document, region, **settings)


def default_primer_target(construct, length: int) -> tuple[int, int]:
    """The region a primer design opens on: the cloning junctions when they are known."""

    left = getattr(construct, "left_junction", None)
    right = getattr(construct, "right_junction", None)
    if left is not None and right is not None:
        start, end = int(left) + 1, int(right)
        if end - start + 1 >= 50:
            return start, end
    return 1, length


def amplicon_fasta(envelope) -> str:
    """Every amplicon the design produced, as FASTA."""

    lines: list[str] = []
    for index, amplicon in enumerate(envelope.results.get("amplicons", []), start=1):
        name = str(amplicon.get("name") or f"amplicon_{index}").replace(" ", "_")
        size = amplicon.get("size_bp", len(amplicon.get("sequence", "")))
        lines.extend(
            [
                f">{name} size_bp={size} coordinates={amplicon.get('coordinates_1b', '')}",
                str(amplicon.get("sequence", "")),
            ]
        )
    return "\n".join(lines) + ("\n" if lines else "")


def primer_report_markdown(envelope, document, *, cloning_method: str) -> str:
    """The full written report for one primer design."""

    lines = [
        f"# Suggested Cloning Primers — {document.name}",
        "",
        f"- Final construct length: {document.length:,} bp",
        f"- Topology: {document.topology}",
        f"- Source: {document.source.method}",
        f"- Cloning workflow: {cloning_method or 'not recorded'}",
        f"- Primer mode: {envelope.settings.get('mode', envelope.tool_id)}",
        "",
        "## Primers",
        "",
    ]
    for primer, row in zip(
        envelope.results.get("primers", []), primer_rows(envelope), strict=True
    ):
        lines.extend(
            [
                f"### {row['Primer name']} ({row['Orientation']})",
                f"- Complete sequence 5′→3′: `{primer['full_sequence']}`",
                f"- Annealing sequence 5′→3′: `{primer['annealing_sequence']}`",
                f"- Binding coordinates: {row['Target coordinates']}",
                f"- Tm: {row['Tm (°C)']} °C; GC: {row['GC (%)']}%",
                "- Hairpin / homodimer / heterodimer Tm: "
                f"{row['Hairpin Tm (°C)']} / {row['Homodimer Tm (°C)']} / "
                f"{row['Heterodimer Tm (°C)']} °C",
                f"- Amplicon: {row['Amplicon size']} bp",
                f"- Added components: {row['Tails / added components'] or 'none'}",
                f"- Warnings: {row['Warnings'] or 'no automatic warning'}",
                "",
            ]
        )
    lines.extend(["## Methods and limitations", ""])
    for evidence in envelope.evidence:
        lines.append(
            f"- **{evidence.kind.value}:** {evidence.statement} {evidence.limitations}".strip()
        )
    for warning in envelope.warnings:
        lines.append(f"- Warning: {warning}")
    lines.extend(["", "## References", ""])
    for reference in envelope.references:
        lines.append(f"- [{reference.title}]({reference.url})")
    lines.extend(
        [
            "",
            "In-silico result—experimental validation is required. Local calculations do not "
            "replace a current database search or wet-lab specificity testing.",
        ]
    )
    return "\n".join(lines) + "\n"
