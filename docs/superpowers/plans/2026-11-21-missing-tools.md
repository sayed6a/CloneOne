# The six tools whose places are kept — a plan, one at a time

Six entries in the toolbar say "not built yet". This is the order to build
them in, what each one is, and what already exists to build it on.

The order is not the order they appear in the toolbar. It is: what the rest
depends on, first; what already has its science written, next; what needs
science written, last. Each slice ends with the app rebuilt and the tests
green, so the app is never half-way through two tools at once.

| # | Slice | Where it sits | What exists already | Size |
|---|---|---|---|---|
| 0 | ~~The two libraries~~ **done** | the repository itself | the library store and its index | medium |
| 1 | ~~Final Construct Annotation~~ **done** | Construct Annotation ▸ Prokaryotic expression | the whole review panel | small |
| 2 | ~~Sequence GC Calculator~~ **done** | Sequence | GC and base counting | small |
| 3 | ~~Sequence Alignment~~ **done** | Sequence | pairwise alignment | medium |
| 4 | ~~RNA Analysis~~ **done** | RNA Analysis | classification; the folding engine is ours to write | large |
| 5 | ~~Prokaryotic Expression Analysis~~ **done** | Protein Analysis ▸ Expression analysis ▸ Prokaryotic | host comparison | medium |
| 6 | Lambda Red Recombineering | Lambda Red | nothing of its own | large |

**Decided.** An annotated construct is saved beside the original, not over
it. Multiple alignment is built, not installed. RNA structure, binding
energy and prediction are CloneOne's own code, not a third-party program —
which also ends the last outside licence question hanging over the app.

**Still open.** One, in slice 5: how deep the prokaryotic expression tool
goes before it repeats Protein Sequence Analysis. It does not block 0–4.

---

## Slice 0 — Sequence Library and Annotation Library · built 21 November 2026

**What it is.** The repository gains two permanent sections. A sequence —
FASTA, GenBank, `.dna`, `.fna`, `.gbk`, a protein or a genome — belongs in
the **Sequence Library**. A result that came out of a tool and is not a
sequence — a map PNG, a table CSV, a report PDF — belongs in the
**Annotation Library**. Each project appears in both, so a project's results
sit under the project's own name.

```
ON THIS MAC
▾ Sequence Library
   ▾ CloneOne
      ▾ DNA seq        fimH LF82.fna
      ▾ Plasmids
▾ Annotation Library
   ▾ CloneOne
        pET26b map.png
        primers.csv

SMART FOLDERS
  Recent · Starred · Trash
```

**Why it comes first.** Every tool after it saves something, and each needs
to know where its output goes. Deciding that once, here, is cheaper than
deciding it six times.

**The work.**

1. `library_store`: two roots, `Sequences/` and `Annotations/`, with the
   project folders mirrored under each. A project created in one appears in
   the other; a project renamed in one is renamed in both.
2. The kind of a file decides its side: the sequence extensions already
   listed in `item_reader.SEQUENCE_EXTENSIONS` go left, everything else
   goes right. Import puts a file on the side its kind belongs to and says
   so.
3. The Save sheet offers folders from the right side only, so a map cannot
   be saved into the Sequence Library by accident.
4. **The move of what is already there.** On first run with the new layout,
   existing projects move under Sequence Library and any PNG, CSV or PDF
   moves to the same project under Annotation Library. Nothing is deleted,
   every item keeps its identity — the scanner matches by content, not by
   path — and the old layout is left in a dated backup folder until the
   owner says it can go.

**What it must not do.** It must not split a project in two in the person's
mind: the same project name, the same order, the same folders inside, on
both sides.

**Tests.** A project created under one side appears under the other; a
GenBank import lands left and a PNG right; the migration moves a mixed
project and every item keeps its id, its stars and its history; a library
already migrated is not migrated twice.

---

## Slice 1 — Final Construct Annotation · built 21 November 2026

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

1. takes a GenBank/SnapGene record from the Sequence Library (`needs_item`),
2. builds the construct with `construct_from_record`, reading topology from
   the record,
3. hands it to `ConstructReviewPanel(rna=False)`,
4. saves the corrected construct as **`<name> annotated`** in the Sequence
   Library beside the original, with the edit history in its metadata, and
   its map and feature table in the Annotation Library under the same
   project.

**What it must not do.** It must not change a base the person did not ask it
to change, and the saved record must say it was reviewed, not that it was
re-designed. The frame-integrity check reports; it never edits.

**Tests.** Load a construct with a known GOI; rename a feature; confirm the
map redraws, the saved record carries the new name and the same bases, and
the original is untouched.

---

## Slice 2 — Sequence GC Calculator · built 21 November 2026

**What it is.** The GC content of a sequence or a chosen region, the base
counts, the GC skew, and a sliding-window plot of both along the sequence.

**What exists.** `cloneone/services/sequence_overview.py` has `gc_percent`
and `base_counts`. The window that opens on a sequence already shows the
whole-sequence figure.

**The work.** A small service,
`cloneone/services/sequence_composition.py`, holding:

- `gc_window(sequence, width, step)` → the GC percentage of each window,
- `gc_skew(sequence, width, step)` → (G−C)/(G+C) per window, which marks the
  replication origin and terminus in a bacterial genome,
- `composition_rows(sequence)` → the counts and percentages as a table,
- melting temperature for a short sequence, by the nearest-neighbour rule
  (SantaLucia & Hicks 2004) that slice 4 brings with it, with the Wallace
  rule named wherever it is used instead.

Then a screen with a region selector, a window-size setting, the table, and
the line chart (`LineChart` in `tools/widgets.py` already draws one).

**Tests.** A sequence of known composition; a window at the sequence end; an
ambiguous base counted as neither G nor C and said so; GC skew of a sequence
with no G or C, which is undefined and must not be reported as zero.

---

## Slice 3 — Sequence Alignment · built 21 November 2026

**What it is.** Two sequences, or several, aligned and shown with their
differences; identity, substitutions, insertions and deletions; the
alignment saved as FASTA or as a table of differences.

**What exists.** `alignment_tools.compare_sequences` — Biopython's
`PairwiseAligner` with a variant caller on top — is written, tested, and
already used by Sequenced Construct Validation.

**Built, not installed.** Multiple alignment is CloneOne's own, by the
progressive method every standard program is built on, so nothing has to be
installed and nothing of anyone else's is shipped:

1. all pairwise alignments, Gotoh's affine gaps (Gotoh 1982) over
   Needleman–Wunsch (1970), which Biopython's aligner already does,
2. a distance from each pair, and a guide tree by neighbour-joining
   (Saitou & Nei 1987),
3. profile-to-profile alignment up the tree (Feng & Doolittle 1987;
   CLUSTAL W, Thompson et al. 1994), sum-of-pairs scored, BLOSUM62 for
   protein and a match/mismatch matrix for DNA,
4. optional iterative refinement: take one sequence out, realign it to the
   rest, keep it if the score improves (the idea MUSCLE is built on,
   Edgar 2004).

**The work.** `cloneone/services/alignment.py` for the above, then a screen:
the reference and the sequences chosen from the library, the alignment drawn
in blocks with positions and the differences marked, identity and gap counts
per pair, and the alignment saved as FASTA or Clustal.

**Honesty.** A progressive alignment is a heuristic: an early mistake is
never corrected later. The tool says so, and says which matrix and which gap
penalties produced what is shown.

**Tests.** A known substitution at a known position; an insertion at the
start; three sequences where the guide tree's order changes the answer, held
to the published order; a protein family with a conserved motif that must
stay in one column; an alignment of one sequence, which is itself.

---

## Slice 4 — RNA Analysis

**What it is.** What an RNA sequence is, what shape it takes, and how
strongly it binds another sequence — classification, secondary structure,
free energy, and duplex binding energy, all computed here.

**What exists.** The classification: `cloneone/services/rna_analysis.py`
(566 lines) holds `classify_rna_sequence`, the category and subtype
catalogues per domain, the guardrails and the CSV export. RNA Gene
Optimization already calls it; nothing exposes it on its own.
`rna_folding.py` is a thin wrapper around ViennaRNA, which is not installed
and is not ours to ship. **It is replaced by our own engine.**

### Why thermodynamics, and not a learned model

The 2025–26 literature is clear enough on this for a desktop tool. Deep
learning predicts well within the families it was trained on and falls back
to, or below, thermodynamic methods on families it has not seen: a November
2025 benchmark built outside the training sets (Archive-NoFam) found no
generalisation advantage, and a 2026 benchmark argues the usual splits
overstate it. RNA language models report gains on some cross-family tasks,
so the picture is not settled. For CloneOne the choice is easy regardless: a
learned model means shipping weights we cannot license, cannot explain, and
cannot defend at the bench, while the nearest-neighbour model is published,
citable, and the same every time it runs.

### The engine, in three steps

**4a — the energy model and the minimum free energy structure.** *Built 21
November 2026, with one thing outstanding: see the note at the end of this
slice.*
`cloneone/services/nucleic_thermodynamics.py`: the nearest-neighbour energy
tables, from the Turner 2009 set published in the NNDB (Turner & Mathews,
*Nucleic Acids Res* 2010) for RNA, and SantaLucia & Hicks (2004) for DNA —
stacks, hairpin, bulge and internal loops, dangling ends, terminal
mismatches, coaxial stacking. Then `rna_structure.py`: Zuker–Stiegler
dynamic programming (Zuker & Stiegler, *NAR* 1981) over those tables,
returning the structure in dot-bracket with its ΔG.

The parameters come from the published tables, not from another program's
files. **seqfold** (MIT) is a reference implementation of exactly this
algorithm and set, and MIT lets us read it and adapt from it with
attribution — which is the quickest honest route to a correct first version.

**4b — how certain the structure is.** McCaskill's partition function
(*Biopolymers* 1990) over the same tables, giving base-pair probabilities,
so the view can show which stems are certain and which are one of several.

**4c — binding energy.** *Built 21 November 2026.* Duplex formation between two sequences — a guide
and its target, a probe and its transcript, a primer and its template —
scored on the same nearest-neighbour model (RNAhybrid's formulation,
Rehmsmeier et al., *RNA* 2004), with the DNA tables giving CloneOne a real
nearest-neighbour melting temperature of its own, where today a missing
Primer3 leaves only the Wallace rule.

**The screen.** The sequence, the source taxon, the classifier's call with
the evidence under it, the composition, the structure drawn with its ΔG, the
pair probabilities, and the duplex calculator. Everything the service refuses
to claim is refused in the interface too: no Rfam, no reference transcripts,
and a call from a motif is not a call from a database.

**How it is proved right.** Against published MFE values for sequences whose
structures are known — tRNA-Phe, 5S rRNA, a riboswitch, a hairpin of known
ΔG — and against the arithmetic by hand for a stack, a hairpin and a bulge,
so that a wrong table entry fails a test rather than quietly biasing every
fold. Where our ΔG differs from the published figure, the tolerance is
stated in the test and the reason named.

**Size.** This is the largest slice and is worth splitting across days:
4a on its own is a week's care, because every table entry has to be right.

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

**The open question.** Protein Sequence Analysis already reports some of
this for a chosen host. Either this tool is the bacterial depth that tool
does not go into — and Protein Sequence Analysis keeps its summary — or that
part moves here and leaves Protein Sequence Analysis to the sequence alone.
My recommendation is the first: keep the summary where it is, add the depth
here. I will build it that way unless told otherwise.

**Tests.** A periplasmic protein with a Sec signal; a cytoplasmic protein
with none; a protein whose aggregation propensity is high and whose
recommendation says so; a host with no profile, refused by name.

---

## Slice 6 — Lambda Red Recombineering

**What it is.** The design of a recombineering experiment: a cassette, the
homology arms that put it where it belongs in the chromosome, the primers
that build it, and the primers that prove it went in.

**What exists.** Nothing of its own. What it can borrow: `primer_design`
for the primers; the local specificity search already written for Design
Primers, which screens an oligo against a supplied genome;
`restriction_mapping` for the cassette's sites; `frame_integrity` for an
in-frame insertion; and, after slice 4, CloneOne's own melting temperatures.

**The work, in order.**

1. `cloneone/services/recombineering.py`:
   - the target site in a supplied genome or chromosome region,
   - homology arms of a chosen length — 35–50 nt is the usual range for
     λ-Red (Datsenko & Wanner, *PNAS* 2000; Murphy 1998) — the length being
     the person's choice, with the range named,
   - the cassette: a user-supplied marker, optionally flanked by FRT or loxP
     for later removal. CloneOne carries no marker, plasmid or strain
     sequence and must not pretend to,
   - the long primers that add the arms to the cassette,
   - verification primers outside both arms, so a product proves insertion
     rather than the cassette,
   - the checks: arms unique in the supplied genome, no internal site the
     design needs, insertion in frame where it is a fusion.
2. The screen, in the Lambda Red group.

**What it must not do.** It must not report a recombination efficiency: that
is a bench result, not a calculation.

**Tests.** A known insertion point with arms of 40 nt; arms that are not
unique, refused with the position of the second match; verification primers
that flank the site; an in-frame fusion and an out-of-frame one.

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

## References the code will cite

- Zuker M, Stiegler P. Optimal computer folding of large RNA sequences.
  *Nucleic Acids Res* 9:133–148 (1981).
- Turner DH, Mathews DH. NNDB: the nearest neighbor parameter database.
  *Nucleic Acids Res* 38:D280–D282 (2010) — the Turner 2009 RNA set.
- SantaLucia J, Hicks D. The thermodynamics of DNA structural motifs.
  *Annu Rev Biophys Biomol Struct* 33:415–440 (2004).
- McCaskill JS. The equilibrium partition function and base pair binding
  probabilities for RNA secondary structure. *Biopolymers* 29:1105–1119
  (1990).
- Rehmsmeier M et al. Fast and effective prediction of microRNA/target
  duplexes. *RNA* 10:1507–1517 (2004).
- Needleman SB, Wunsch CD. *J Mol Biol* 48:443–453 (1970); Gotoh O.
  *J Mol Biol* 162:705–708 (1982).
- Feng DF, Doolittle RF. *J Mol Evol* 25:351–360 (1987); Thompson JD et al.
  CLUSTAL W. *Nucleic Acids Res* 22:4673–4680 (1994); Edgar RC. MUSCLE.
  *Nucleic Acids Res* 32:1792–1797 (2004); Saitou N, Nei M. *Mol Biol Evol*
  4:406–425 (1987).
- Datsenko KA, Wanner BL. One-step inactivation of chromosomal genes.
  *PNAS* 97:6640–6645 (2000).
- seqfold (MIT) — a reference implementation of Zuker over the NNDB tables,
  read and attributed, not shipped.


---

## Slice 4a as built, and what it leaves open

`cloneone/services/nucleic_thermodynamics.py` holds the tables and
`cloneone/services/rna_structure.py` the fold: Zuker's recurrences over
three matrices, no lonely pairs, hairpins, bulges, internal loops and
multibranch junctions, for RNA and for DNA, at any temperature. `fold`
predicts a structure; `energy_of` scores one that someone else proposes,
so a structure known from the bench can be compared with the prediction
rather than taken on trust.

The tables are the Turner set for RNA and SantaLucia & Hicks for DNA, taken
from seqfold 0.7.18 (MIT, attributed in THIRD_PARTY_NOTICES.md and in the
module). Ten published RNA stacks and ten published DNA stacks are checked
against their papers by test, and match within 0.07 kcal/mol — the rounding
in the encoded entropies.

**What is outstanding.** That set carries no stable-tetraloop bonuses, no
coaxial stacking and no logarithmic multibranch term. Measured: yeast
tRNA-Phe does not fold into its cloverleaf, which this model scores about
8.8 kcal/mol worse than the long hairpin it prefers. Hairpins, stem-loops
and duplexes are scored well; a multibranch RNA is not yet predicted
reliably. A test holds that gap so it cannot change silently.

Before the RNA Analysis screen is built on this engine, the owner should
decide where the missing terms come from:

1. transcribe the Turner 2004/2009 tetraloop and coaxial-stacking tables
   from the NNDB, which publishes them as scientific data;
2. take them from RNAstructure (GPL) or ViennaRNA (its own licence) —
   either of which would put CloneOne back in the licence position the
   November audit got it out of, and so is not recommended;
3. ship the engine as it is, with the structure view limited to what it
   does well and the limitation stated in the tool.

My recommendation is 1, and in the meantime 3 for anything that ships.


## Slice 4c as built, and the hairpin tables that are still missing

`nucleic_thermodynamics.duplex` scores two strands annealed along their
whole length — stack by stack, with SantaLucia & Hicks initiation at both
ends, the symmetry term for a self-complementary strand, and magnesium
counted as sodium — and gives CloneOne its own nearest-neighbour melting
temperature. Against Primer3, on five oligos of 10 to 24 bases, the two
agree to 0.01 °C; a poly-T twenty-mer is the one outlier at 0.72 °C. The
GC Calculator now reports that value as the one to trust whether or not
Primer3 is installed, with Wallace's rule and the salt-adjusted GC rule
kept beside it for context.

A mismatched duplex is refused rather than approximated: this is the model
for a perfect duplex, and a bulged or mismatched one needs the loop terms
the folding engine carries.

**The hairpin bonus tables could not be obtained.** The NNDB names its
triloop, tetraloop and hexaloop files on its Turner 2004 hairpin page, and
every one of those files, in both plain text and HTML, returns 404 from the
server. The only other sources are RNAstructure (GPL) and ViennaRNA (its
own licence), and taking tables from either would undo what the November
audit fixed. So the stable-tetraloop bonuses remain missing, along with
coaxial stacking, and tRNA-Phe still does not fold into its cloverleaf.

What that leaves for the owner to decide:

- transcribe the tables from the papers themselves — Mathews et al. (2004)
  for the free energies and Lu, Turner & Mathews (2006) for the enthalpies,
  both of which print the lookup tables in full; or
- write to the Turner lab for the parameter files, which they publish for
  exactly this use; or
- leave the structure view scoped to hairpins, stems and duplexes, where
  this model is sound, and say so in the tool.


## The hairpin tables, obtained from the papers (22 November 2026)

The owner supplied Mathews et al. (*PNAS* 101:7287–7292, 2004) with its
supplementary files and Lu, Turner & Mathews (*Nucleic Acids Res*
34:4912–4924, 2006) with its supplement. Table 2 of each was transcribed
directly from the paper: the free energies from 2004, the enthalpies from
2006. Two sequences do not line up between the two tables — 2004 lists
ACAGUUCU where 2006 lists ACAGUGUU, and 2006 alone carries CUUUGG — so the
unmatched enthalpies are left out and ACAGUUCU keeps its 37 °C value at
every temperature, which the module says where it applies it.

The same paper gave three more things the model was missing, all now in:

- the rest of Turner's hairpin equation — the UU/GA and GG first-mismatch
  bonuses, the special G·U closure bonus, the oligo-C penalties and the
  A·U / G·U terminal penalty;
- the multibranch approximation CloneOne should be using: a + c·helices
  with a = 9.3 and c = −0.9, no term for the unpaired bases, in place of
  the per-unpaired charge the encoded tables came with;
- dangling ends on helices that open into a multibranch or exterior loop.

Measured on yeast tRNA-Phe, the gap between what the model predicts and
the cloverleaf the molecule takes went from **8.8 to 5.3 kcal/mol**. What
remains is coaxial stacking, which the 2004 paper adds to RNAstructure's
dynamic programme and which needs matrices this implementation does not
have. It is deliberately absent from both the fold and the scoring, so
that the two never disagree about the same structure.


## Coaxial stacking, as far as the papers reach (22 November 2026)

The supporting information to Mathews et al. (2004) prints the recursions
RNAstructure uses for coaxial stacking, and those are now implemented for
the case the parameters in hand support: **flush** stacking, where two
helices sit against each other with no base between them. It is in the
search and in the scoring — in a multibranch loop between two branches and
between the closing pair and the branch beside it, and in the exterior
loop between neighbouring helices — along with the terminal A·U / G·U
penalty the same recursions apply at every helix end.

Stacking across a single intervening mismatch is not implemented. It needs
RNAstructure's coaxstack and tstackcoax tables, which are in neither
paper, and inventing them from the ordinary mismatch table would be
making numbers up.

`fold` now reports what the full energy function makes of the structure it
found, rather than what the recurrences scored on the way. The two agree
on about twenty-nine sequences in thirty; where they differ, by up to 2
kcal/mol, a coaxial stack straddles a split the search had to make. Both
numbers are on the `Structure`, and tests hold that the search is never
the optimistic one.

Measured on yeast tRNA-Phe, across the day: **8.8 → 5.3 → 4.5 kcal/mol**
between the predicted structure and the cloverleaf. What is left is the
mismatch-mediated stack between the D-arm and the anticodon arm.


## The engine, finished (22 November 2026)

The owner supplied Zuker, Mathews & Turner's practical guide (1999) and the
Lu/Turner/Mathews enthalpy paper with its supplement. Two things came out
of them that finished the job.

**The real bug.** Scored with the loop tables as they were encoded, a 1×1
internal loop cost nothing, and a 1×2 or 2×2 loop *paid* — −1.99 and −0.97
kcal/mol. A long helix broken by small loops was therefore cheaper than a
cloverleaf, which is why tRNA-Phe would not fold. Lu et al. (2006) Table 6
gives Turner's own approximation and Table 5 the matching enthalpies, and
both are now implemented: initiation by size, 0.6 per base of asymmetry,
0.7 for each A·U or G·U closing the loop, and the bonus the first
non-canonical pair earns at each end. Those same loops now cost +0.5, +3.0
and +1.1.

**The result.** Yeast tRNA-Phe folds into its cloverleaf — all 21 base
pairs, 100% agreement — at −23.4 kcal/mol against the −22.3 mfold 3.0
publishes for the same molecule. The acceptor stem is scored stack by
stack exactly as mfold prints its own working: −3.4, −2.4, −1.5, −1.3,
−1.1, helix −9.7. Tests hold both.

Still absent, and stated in the module: coaxial stacking across a single
mismatch (its tables are in neither paper), and the measured 2×2 table,
so a tandem G·A loop reads less stable than it is. The 2×2 periodic table
is in Mathews 2004 Table 6 and Lu 2006 Table 4, both as scans — a day's
careful transcription if the owner wants it.


## Slice 4 finished: the RNA Analysis screen (22 November 2026)

The screen asks the three questions the engine can answer: what the RNA is
(the classifier, with the basis of its call beside it), what it is made of
(the composition, in RNA letters), what shape it takes (the fold, drawn
over the sequence in blocks, with its ΔG and the number of stems), and —
where a second strand is given — what it would take to pull the two apart.

The classifier's own honesty carries into the interface: no Rfam, no tRNA
database, no reference transcripts, and a call from a motif is reported as
a call from a motif.

Coaxial stacking across a mismatch and the measured 2×2 table are left for
later and are registered in `docs/SCIENTIFIC_LIMITS.md`, which the audit
now names as the first place to look.

Remaining from the original six: Prokaryotic Expression Analysis (slice 5)
and Lambda Red Recombineering (slice 6).


## Slice 5 built (22 November 2026)

Prokaryotic Expression Analysis sits where the plan put it, under Protein
Analysis ▸ Expression analysis ▸ Prokaryotic, and adds the bacterial depth
rather than taking anything away from Protein Sequence Analysis, which was
the owner's decision.

It reads a protein as it stands or translates a gene with the bacterial
code, keeping the coding DNA. For the chosen host and objective it reports
where the sequence points and on what evidence, how the three bacterial
contexts compare, the sequence liabilities, both solubility rules — saying
so plainly when they disagree — the AGGRESCAN hot spots, and, where a 5′
end is given, whether a Shine-Dalgarno core sits in the 4–14 nt window
before the start codon.

One tool remains from the original six: Lambda Red Recombineering.


## Slice 6 built — the six are done (22 November 2026)

Lambda Red Recombineering designs the experiment the plan asked for:
`cloneone/services/recombineering.py` cuts the homology arms out of the
record either side of the target, builds the linear fragment — arm, an
optional FRT or loxP site, the person's cassette, the site, arm — writes
the two long primers that make that fragment from the cassette in one PCR,
and places the two verification primers outside both arms, clear of them
by 50 bases, so the junction falls inside the product and a band proves
the chromosome changed rather than proving the cassette exists.

Three operations, each with what it actually needs: a replacement, a
deletion, and an insertion at a point. A deletion carries no cassette, so
the screen puts the cassette away and the fragment — the two arms joined —
comes back as an oligo to order on either strand, which is the oligo-only
route that needs Beta alone (Ellis, Yu & Court, *PNAS* 98:6742, 2001). The
bottom-strand oligo says why it is there: a single-stranded oligo
recombineers far better in the lagging-strand orientation, and which
strand that is depends on where the locus sits relative to the origin,
which a piece of sequence does not say.

What the design can vouch for is reported as checks, not as confidence:
each arm unique in the record, the cassette foreign to the locus, how many
bases leave, the reading frame across the junction where the gene's start
was given, both primer pairs sharing one annealing temperature, each
verification primer unique and clear of its arm, and the two expected
product sizes with the difference between them. Against all of that sits
one row that is always there: **Recombination efficiency — Not
calculated.** Nothing in a sequence predicts how often the event happens.

CloneOne carries no marker, no plasmid and no strain; the FRT and loxP
sequences are carried as published recognition sites, the way restriction
sites are.

That closes the six tools planned on 21 November. `PLANNED_ROUTES` is now
empty and the catalogue holds 26 ready tools.
