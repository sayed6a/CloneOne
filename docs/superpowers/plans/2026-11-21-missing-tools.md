# The six tools whose places are kept — a plan, one at a time

Six entries in the toolbar say "not built yet". This is the order to build
them in, what each one is, and what already exists to build it on.

The order is not the order they appear in the toolbar. It is: what already
has its science written, first; what needs science written, last. Each slice
ends with the app rebuilt and the tests green, so the app is never half-way
through two tools at once.

| # | Tool | Where it sits | What exists already | Size |
|---|---|---|---|---|
| 1 | Final Construct Annotation | Construct Annotation ▸ Prokaryotic expression | the whole review panel | small |
| 2 | Sequence GC Calculator | Sequence | GC and base counting | small |
| 3 | Sequence Alignment | Sequence | pairwise alignment | medium |
| 4 | RNA Analysis | RNA Analysis | classification and folding | medium |
| 5 | Prokaryotic Expression Analysis | Protein Analysis ▸ Expression analysis ▸ Prokaryotic | host comparison | medium |
| 6 | Lambda Red Recombineering | Lambda Red | nothing of its own | large |

Three decisions are the owner's and are listed at the end. None of them
blocks slice 1, 2 or 5.

---

## Slice 1 — Final Construct Annotation

**What it is.** A finished construct is opened from the library, its
annotation is read and corrected, its reading frame is checked, its map is
drawn, and the corrected construct is saved back. Today this can only be
reached at the end of a cloning run: close the tool and the only way back to
the construct is to clone it again.

**What exists.** `ConstructReviewPanel` in
`cloneone/desktop/tools/construct_review.py` already does every part of this
— the annotation editor, the frame check, the codon/translation view, the
map and the exports. Both cloning tools embed it.
`final_review_tools.construct_from_record()` builds the construct object
from a record, and `prepare_review_construct()` gives its features their
review identities.

**The work.** A `ToolScreen` that:

1. takes a GenBank/SnapGene record from the library (`needs_item`),
2. builds the construct with `construct_from_record`, reading topology from
   the record,
3. hands it to `ConstructReviewPanel(rna=False)`,
4. saves the corrected construct back as a new record, with the edit history
   in its metadata.

**What it must not do.** It must not change a base the person did not ask it
to change, and the saved record must say it was reviewed, not that it was
re-designed. The frame-integrity check reports; it never edits.

**Open question for the owner.** Saving: a new version beside the original,
or over it? My recommendation is a new record named `<name> annotated`, so
the construct the cloning run produced is never lost.

**Tests.** Load a construct with a known GOI; rename a feature; confirm the
map redraws and the saved record carries the new name and the same bases.

---

## Slice 2 — Sequence GC Calculator

**What it is.** The GC content of a sequence or a chosen region, the base
counts, the GC skew, and a sliding-window plot of both along the sequence.

**What exists.** `cloneone/services/sequence_overview.py` has `gc_percent`
and `base_counts`. The window that opens on a sequence already shows the
whole-sequence figure.

**The work.** A small service —
`cloneone/services/sequence_composition.py` — holding:

- `gc_window(sequence, width, step)` → the GC percentage of each window,
- `gc_skew(sequence, width, step)` → (G−C)/(G+C) per window, which marks the
  replication origin and terminus in a bacterial genome,
- `composition_rows(sequence)` → the counts and percentages as a table,
- melting temperature for a short sequence, by the nearest-neighbour rule
  already in `primer_thermodynamics`, with the Wallace rule named where it
  is used instead.

Then a screen with a region selector, a window-size setting, the table, and
the line chart (the chart widget exists: `LineChart` in `tools/widgets.py`).

**Tests.** A sequence of known composition; a window at the sequence end;
an ambiguous base (N) counted as neither G nor C and said so.

---

## Slice 3 — Sequence Alignment

**What it is.** Two sequences, or several, aligned and shown with their
differences; identity, substitutions, insertions and deletions; the
alignment saved as FASTA or as a table of differences.

**What exists.** `alignment_tools.compare_sequences` — Biopython's
`PairwiseAligner` with a variant caller on top — is written, tested, and
already used by Sequenced Construct Validation. Pairwise alignment needs no
new science and no new software.

**The work, in two steps.**

*Step 3a, pairwise.* A screen that takes one sequence from the library as
the reference, a second from the library or pasted, and reports identity,
the variant table and the aligned pair in blocks with positions, as the
sequence window already draws them. DNA and protein, with the matrix named
(identity for DNA, BLOSUM62 for protein).

*Step 3b, multiple.* Multiple alignment is not something to write by hand.
It needs MUSCLE or MAFFT, which CloneOne does not carry. The pattern is the
one Primer3 already uses: `cloneone/extras.py` names the program, the tool
says what is missing and the line that installs it, and the tool works
without it for pairwise. **This step waits on the owner's decision below.**

**Tests.** A known substitution at a known position; an insertion at the
start; a protein pair with a conservative substitution; the refusal message
when no aligner is installed.

---

## Slice 4 — RNA Analysis

**What it is.** What an RNA sequence is — its class and subtype from its
annotation and from transparent motif and length checks — its composition,
and its secondary structure where a folding program is installed.

**What exists.** Most of it. `cloneone/services/rna_analysis.py` (566 lines)
holds `classify_rna_sequence`, the category and subtype catalogues per
domain, the guardrails, and `rna_analysis_csv`.
`cloneone/services/rna_folding.py` wraps ViennaRNA, detected at runtime and
never required. RNA Gene Optimization already calls the classifier; nothing
exposes it on its own.

**The work.** A screen with: the sequence, the source taxon, the classifier's
call with the evidence it rests on, the composition, and — where ViennaRNA
is installed — the structure, its free energy, and the dot-bracket string.
The service's own honesty must survive into the interface: it does not
bundle Rfam, it does not match reference transcripts, and a call from a
motif is not a call from a database.

**Open question for the owner.** ViennaRNA's licence. It is free for
academic use and not under a licence CloneOne can simply ship, so it would
be an extra the person installs, like Primer3. Confirm before 4 is built.

**Tests.** A tRNA by annotation; a tRNA by motif with no annotation; an
mRNA; a sequence the classifier refuses to call, and the refusal read as a
refusal rather than a negative result.

---

## Slice 5 — Prokaryotic Expression Analysis

**What it is.** The bacterial counterpart of Protein Targeting & Secretion
Analysis: for a protein and a chosen bacterial host, what to expect of
expression and where the protein will end up — cytoplasm, periplasm or
medium — and what stands in the way.

**What exists.** `cloneone/services/expression_host_analysis.py` already
compares host contexts, and its first three are *E. coli* cytoplasm,
*E. coli* periplasm and *Bacillus* secretion.
`protein_profiling.profile_protein_expression` supplies the hydropathy
windows, the signal-peptide candidate, the low-complexity and basic-cluster
regions. `protein_solubility` and `protein_aggregation` supply the
solubility index and the aggregation propensity.
`frame_integrity.ribosome_binding_site` supplies the Shine–Dalgarno check
and its 4–14 nt spacing window.

**The work.** A screen that reads a protein (or a CDS it translates) and a
bacterial host, and reports: predicted compartment with the evidence for it,
signal peptide if one is recognised, solubility and inclusion-body
propensity, rare-codon and GC obstacles where a linked CDS is given, and the
Shine–Dalgarno spacing where a 5′ context is given.

**Open question for the owner.** Protein Sequence Analysis already reports
some of this for a chosen host. Either this tool is the bacterial depth that
tool does not go into — and Protein Sequence Analysis keeps its summary — or
that part moves here and leaves Protein Sequence Analysis to the sequence
alone. Say which; I would keep the summary and add the depth here.

**Tests.** A periplasmic protein with a Sec signal; a cytoplasmic protein
with none; a protein whose aggregation propensity is high and whose
recommendation says so; a host with no profile, refused by name.

---

## Slice 6 — Lambda Red Recombineering

**What it is.** The design of a recombineering experiment: a cassette, the
homology arms that put it where it belongs in the chromosome, the primers
that build it, and the primers that prove it went in.

**What exists.** Nothing of its own. What it can borrow: `primer_design`
(Primer3 behind `primer3_runtime`) for the primers; the local specificity
search already written for Design Primers, which screens a primer against a
supplied genome; `restriction_mapping` for the cassette's sites;
`frame_integrity` for an in-frame insertion.

**The work, in order.**

1. A service, `cloneone/services/recombineering.py`:
   - the target site in a supplied genome or chromosome region,
   - homology arms of a chosen length (35–50 nt is the usual range for
     λ-Red; the length is the person's, with the range named),
   - the cassette: a user-supplied marker, optionally flanked by FRT or loxP
     for later removal — CloneOne carries no marker sequence and must not
     pretend to,
   - the long primers that add the arms to the cassette,
   - verification primers that sit outside both arms, so a product proves
     insertion rather than the cassette,
   - the checks: arms unique in the supplied genome, no internal restriction
     site needed by the design, insertion in frame where it is a fusion.
2. The screen, in the Lambda Red group.

**What it must not do.** It must not supply a marker, a plasmid or a strain,
and it must not report a recombination efficiency: that is a bench result,
not a calculation.

**Tests.** A known insertion point with arms of 40 nt; arms that are not
unique, refused with the position of the second match; verification primers
that flank the site; an in-frame fusion and an out-of-frame one.

---

## The three decisions

1. **Final Construct Annotation saving** — a new record beside the original
   (my recommendation), or over it.
2. **Multiple alignment** — MUSCLE or MAFFT as an installed extra, or
   pairwise only for now.
3. **ViennaRNA** — an installed extra for RNA structure, or RNA Analysis
   without folding.

Slices 1, 2 and 5 need none of these answered.

---

## How each slice goes

The same shape every time, which is how the twenty tools already here were
built:

1. the service first, with its tests, and the papers it implements named in
   the module,
2. the screen, reading the service and nothing else,
3. the route into `registry.NATIVE_SCREENS`, and `ready=True` in
   `tool_catalog`, which takes the place out of the "not built yet" list,
4. the tool's own tests beside the other tools' tests,
5. both desktop halves and the web suite,
6. the app rebuilt and installed, the commit on develop and main.
