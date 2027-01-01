# Validation status

`README.md` states that "tools that have not passed their scientific validation
stage remain disabled." This file says, for each tool that *is* available, what
that validation consists of — which of its outputs are checked against values
CloneOne did not produce, which are only checked for internal consistency, and
which are declared heuristics making no accuracy claim at all.

It is written because the policy was easier to state than to verify. A reader
who wants to know whether a particular number can be trusted should be able to
find out without reading the test suite.

**This file is a statement about tests, not about fitness for use.** A tool
marked `externally-anchored` has been shown to agree with a published reference
on the cases tested. That is the strongest claim made anywhere in this project
and it is still not a claim that a result is correct for your sequence, your
construct or your experiment. Every result needs experimental verification.

## How to read the states

CloneOne does not use a `validated` / `not validated` split. The split hides the
difference between a number checked against an outside authority and a number
checked against a second run of the same code, and that difference is the whole
question. The states below are ordered from strongest evidence to weakest.

| State | What it means |
| --- | --- |
| `externally-anchored` | Compared against values this project did not compute: a curated database record, a published table, or a coordinate from a published map. A second implementation of the same formula does not qualify. |
| `cross-checked` | Compared against an independent implementation of the same model, or against a second transcription of the same table living elsewhere in this repository. Catches transcription and equation errors; cannot catch a wrong model. |
| `delegated` | The calculation is performed by an established external program, not by CloneOne. What is tested here is that CloneOne passes the right inputs, reports the right conditions, and does not misattribute the method. |
| `internally-tested` | Behaviour, wiring, edge cases and refusals are tested. No outside reference is consulted. The arithmetic is tested against what the code is supposed to do, not against what the world says. |
| `declared-heuristic` | The module labels its own values a prototype, preset or heuristic in its source, and the interface repeats that. No accuracy claim is made, so there is nothing to validate against. |
| `review-required` | Named in the README's launch blocker as needing independent qualified review before public launch. Not a statement that anything is wrong; a statement that nobody outside this project has checked it. |

A tool usually carries more than one state, because its outputs do not all have
the same standing. Where that is so, the per-output detail is in section 2.

## 1. Tools

The fifteen tools below are the ones registered in
`cloneone/data/public_tools.json` and reachable at `/tools/<slug>`.

| Tool | State | Anchored against | Covering tests |
| --- | --- | --- | --- |
| `dna_translation` | `externally-anchored` | The `/translation` qualifiers NCBI curators deposited for the pBR322 CDSs, and NCBI's published genetic-code tables | `tests/science/test_translation_ground_truth.py` (11), `tests/science/test_codon_tables.py` (14), `tests/science/test_edge_cases.py` (24), `tests/science/test_codon_translation_equivalence.py` (5) |
| `orf_finder` | `externally-anchored` | The same GenBank CDSs, including a minus-strand ORF and a GTG initiation codon | `tests/science/test_translation_ground_truth.py` (11) |
| `restriction_sites` | `externally-anchored` | Restriction coordinates from the published pBR322 and pUC19 maps; each reported coordinate is independently verified to land on the recognition sequence | `tests/science/test_reference_plasmids.py` (13) |
| `protein_analysis` | `externally-anchored` for mass, length and extinction coefficient; `cross-checked` for Abs 0.1%, the monoisotopic mass, and — against ExPASy on 1 Jan 2027 — **the pI, the instability index, the aliphatic index and GRAVY**; **`delegated` for the net-charge curve** (deliberately the pI's own model). The pI and the instability index are also still delegated: Biopython computes both | UniProtKB `molWeight` for four reference proteins; Gill & von Hippel's published per-residue constants, recomputed from the paper | `tests/science/test_protein_properties_ground_truth.py` (23 functions, 89 cases, 3 of them skipped where the protein can form no cystine) |
| `plasmid_map` | `externally-anchored` for its restriction layer; `internally-tested` for feature rendering and map assembly | As `restriction_sites` | `tests/science/test_reference_plasmids.py` (13), plus 7 non-science test modules |
| `reverse_complement` | `cross-checked` | Agreement across every module that handles IUPAC ambiguity codes, after a real defect in which cleaning deleted them | `tests/science/test_edge_cases.py` (24) |
| `primer_design` | `delegated` to Primer3 for melting temperature and oligo selection; `internally-tested` for the design path; `cross-checked` for the ambiguity fallback | Primer3's own implementation. The fallback Wallace rule used for degenerate primers is tested for how far it sits from the nearest-neighbour value, so it cannot be mistaken for one | `tests/science/test_degenerate_primers.py` (19), `tests/test_science_review_fixes.py` |
| `rna_expression_cloning` | `externally-anchored` for folding and for the thermodynamic tables; `internally-tested` for the cloning workflow around them | mfold 3.0's published folding of yeast tRNA-Phe (Zuker, Mathews & Turner 1999, Table 4) and SantaLucia & Hicks (2004) Table 1, term by term | `tests/science/test_thermodynamics_ground_truth.py` (12), `tests/science/test_domain_limits.py` (9), `tests/test_rna_structure.py` (17) |
| `rna_final_construct_validation` | `externally-anchored` for the shared folding and thermodynamic layer; `internally-tested` for construct validation | As above | As above, plus 7 non-science test modules |
| `plasmid_design` | `internally-tested` | Nothing outside the project. Component sources are user-supplied only, by policy and by test | 8 non-science test modules |
| `eukaryotic_sequence_analysis` | `internally-tested` | Nothing outside the project. Cites Kozak (1987) and the INSDC feature table in its references | 7 non-science test modules |
| `eukaryotic_cassette_validator` | `internally-tested` | Nothing outside the project. Cites Sikorski & Hieter (1989) and Smith, Summers & Fraser (1983) | 7 non-science test modules |
| `protein_targeting` | `internally-tested` | Nothing outside the project. Cites SignalP 6.0 and DeepLoc 2.0 as the published methods it does **not** run — see section 3 | 7 non-science test modules |
| `crispr_guide_finder` | `review-required`, `internally-tested` | Nothing outside the project. The rule catalogue is source-linked but has not been independently reviewed; [docs/SCIENTIFIC_REVIEW_PACKET.md](docs/SCIENTIFIC_REVIEW_PACKET.md) is the packet a reviewer is sent | `tests/science/test_method_provenance.py` (22), `tests/science/test_review_packet.py` (8), 3 non-science test modules |
| `codon_optimization` | `declared-heuristic` | Nothing, by design. `cloneone/legacy/expression_tools.py` calls its host tables "intentionally compact 'preferred synonymous codon' maps rather than full organism-wide frequency tables" and labels them prototype presets | 5 non-science test modules |

Counts in brackets are test functions in that module. "N non-science test
modules" means N modules outside `tests/science/` name the tool's service
modules; it is a count of files that exercise or reference the service, not a
measure of how thoroughly they do so, and it is given only where there is no
external anchor to report instead.

## 2. Where a tool's outputs differ in standing

### `protein_analysis`

The most-used tool and the one with the most varied evidence, so it is set out
in full.

| Output | State | Why |
| --- | --- | --- |
| Residue count, average mass | `externally-anchored` | Against UniProtKB's curated `molWeight` for P00698, P69905, P02769 and P00760. Agreement is within 1 Da, worst case 0.64 Da, which is their rounding |
| Extinction coefficient | `externally-anchored` | Recomputed from Gill & von Hippel (1989) constants (5500, 1490, 125). Biopython is not consulted for the expected value. Exact agreement, both the reduced and the cystine limit |
| Monoisotopic mass | `cross-checked` | Added 22 December 2026. Biopython's `ProteinAnalysis(monoisotopic=True)` sums per-residue masses; the test weighs the molecular formula `_atomic_composition` builds with IUPAC monoisotopic *atomic* masses and requires agreement within 0.01 Da. Those five atomic masses are physical constants, not a method paper's table, so this is not the circular check that blocked the pI — but it is two routes through one dependency's residue data, hence `cross-checked` and not `externally-anchored`. **Updated 1 January 2027:** ExPASy's Compute pI/Mw reports the monoisotopic mass beside the pI, and its four values agree with CloneOne to 0.005 Da, the precision ExPASy prints. That is a second route from outside the repository, so the formula check is no longer the only evidence — but ExPASy computes the mass too, so the state does not change. A *published* monoisotopic mass for the reference panel would still be the anchor |
| Abs 0.1% (A280 of 1 g/L) | `cross-checked` | Added 22 December 2026. Derived, not delegated: the molar coefficient over the average mass. The test recomputes it from the two fields and asserts to 1e-6, which is tight enough to catch division by the monoisotopic mass instead — the error that would otherwise be invisible at ~0.05%. Verified by mutation |
| Net charge vs pH curve | `delegated` | Added 22 December 2026, and deliberately **not** an independent calculation: it comes from `IsoelectricPoint.charge_at_pH`, the same object whose `pi()` produces the reported pI, so the curve cannot cross zero anywhere but at that pI. Tested by bracketing the reported pI between the last positive and first negative exported point, and by asserting the curve falls monotonically — the property that makes the pI a single root. It therefore inherits whatever standing the pI has — as of 1 January 2027, agreement with ExPASy — and adds no confirmation of its own. Side-chain pKa values shift in a folded protein; the limitation says so |
| Molecular formula and atom counts | `cross-checked` | Against the composition the same call returns, plus a nitrogen mass-fraction sanity check |
| GRAVY | `cross-checked` | Against a second, independently transcribed Kyte–Doolittle table in `cloneone/services/protein_profiling.py`, which catches a transcription error in either copy, and from 1 January 2027 against ExPASy ProtParam's values for the four reference proteins (−0.150, 0.048, −0.429, 0.016), which catches both copies being wrong the same way. Still not an anchor: ProtParam averages the same published scale |
| Aliphatic index | `cross-checked` | Ikai's (1980) formula recomputed from composition, and from 1 January 2027 compared with ExPASy ProtParam (81.70, 90.77, 77.46, 82.03). Agreement to ProtParam's two printed decimals on all four |
| Theoretical pI | `cross-checked`, and still `delegated` | **Raised from `delegated` alone on 1 January 2027.** The calculation is still Biopython's — `protein_analysis.py:210` calls `ProteinAnalysis.isoelectric_point()`, which delegates to `IsoelectricPoint.pi()` — and everything `delegated` requires is still tested: the sequence handed to Biopython is the sequence reported, the number comes back unchanged, and the acidic/neutral/basic reading beside it, which *is* CloneOne's, follows the number. What is new is an outside comparison. The four reference proteins were submitted to ExPASy's Compute pI/Mw, the tool published with the Bjellqvist pKa set, and CloneOne agrees on all four to within 0.005 — ExPASy prints two decimals, so that is its own precision: 9.36/9.3646, 8.72/8.7169, 5.82/5.8227, 8.40/8.4006. The values are vendored in `tests/science/reference_data.py` with their retrieval date. **This is not an anchor, and the earlier entry's word "pending" was the wrong target.** The table above rules out "a second implementation of the same formula", and ExPASy is precisely that: the same pKa set over the same sequence, so a pKa value wrong in both would pass. **The second pKa set arrived on 1 January 2027** and is the row below. The self-consistency check remains: net charge is within 1e-3 of zero at the reported pI |
| pI — how much is the pKa set? | `cross-checked`, and the useful number | Added 1 January 2027, and the most important line in this table for anyone reading a pI off the screen. Agreement with ExPASy to 0.005 is the precision of *one calculation repeated*, not of the quantity. Running the same Henderson–Hasselbalch bisection over the same sequences with **EMBOSS's `Epk.dat` pKa set** instead of Bjellqvist's gives 9.2077, 8.9349, 6.0822 and 8.0571 — deltas of **−0.157, +0.218, +0.259 and −0.344**. Two orders of magnitude more than the implementation agreement, in both directions, so it is a spread and not a correctable bias. A test holds those deltas to what the two sets actually produce, and `protein_analysis.py` now carries the limitation in the words above. The nine EMBOSS values are transcribed in `tests/science/reference_data.py`; no EMBOSS file is vendored and no EMBOSS code is adapted |
| Instability index | `cross-checked`, and still `delegated` | **Corrected 22 December 2026; previously recorded as uncovered, with a reason that was wrong.** The reason given was that "Guruprasad's DIWV matrix is not held in this repository in a form that could check it". Biopython ships it as `Bio.SeqUtils.ProtParamData.DIWV` and Biopython is a declared dependency, so the matrix is present; what is not possible is an *anchor*, because checking Biopython's result against Biopython's own table is circular. The index is covered as a delegation: `protein_analysis.py:200` calls `ProteinAnalysis.instability_index()`, the value is reported unchanged, and the threshold of 40 — CloneOne's own — is tested on both sides of it with homopolymers chosen by measurement. **Raised to `cross-checked` on 1 January 2027.** ExPASy's ProtParam computes the index and prints it, so there was a third party to ask after all; the obstacle was only ever that nothing built inside this repository could check Biopython against Biopython. CloneOne agrees on all four reference proteins to ProtParam's printed precision: 19.86, 6.97, 40.28, 21.57. ProtParam also prints the stability call as a word, and serum albumin is the case the homopolymers cannot supply — at 40.28 it falls a quarter of a unit on the unstable side of the threshold, so both implementations have to put a real protein on the same side of the line. Same limit as the pI: ProtParam sums the same DIWV matrix, so a wrong matrix would pass in both |
| Solubility, aggregation | `internally-tested` | `protein_solubility.py` and `protein_aggregation.py` implement Wilkinson–Harrison, the Solubility-Weighted Index (Bhandari 2020) and the AGGRESCAN a3v scale with their published coefficients, and declare their own limits. The coefficients are asserted by test; no predicted value is compared against a measured one |
| Model confidence (pLDDT) and its bands | `delegated` | Added 1 January 2027. The numbers are AlphaFold's, read from the B-factor column of a model AlphaFold DB published; CloneOne runs no structure prediction and the bands at 90, 70 and 50 are AlphaFold's own. What is tested is what `delegated` requires — that one value per residue is read from the alpha carbons in the model's own numbering, that a duplicated alpha carbon is counted once so no boundary shifts, and that a file whose B-factor column is **not** on the 0–100 pLDDT scale is refused rather than read as confidence, which is the failure that would otherwise produce a confident-looking disorder map of an experimental structure's atomic displacement |
| Ordered segments and the reported construct extent | `declared-heuristic` | Added 1 January 2027. The order threshold, the bridging gap and the minimum segment length are **CloneOne's display choices, not published values**, and they move the reported boundary. The module says so in its source, the interface repeats it, and the three thresholds travel inside every result. No accuracy claim is made, so there is nothing to validate against; what is tested is that the segmentation does what its own docstring says and that no note calls the result a solubility prediction, a yield or a validated boundary. **Its sensitivity is measured rather than asserted to be small:** on a profile with a low-confidence shoulder either side of a confident core, moving the order threshold between two defensible values — 50 and 70, the boundary AlphaFold itself draws between "low" and "confident" — moves the reported start by 10 residues and the reported end by 9. That spread is the figure a person choosing where to truncate is entitled to, and `tests/science/test_structure_confidence.py` asserts it so a change in the segmentation appears as a changed measurement rather than passing quietly |
| Structural homologs | `delegated` | Added 1 January 2027. Every score is Foldseek's, from a database the person downloaded. CloneOne assembles the command line, reads the table back and classifies each target as experimental (PDB) or predicted (AlphaFold). What is tested is that the command names the flags Foldseek documents, that a row with the wrong number of columns is dropped rather than misaligned, and that the two measures Foldseek cannot produce from a ProstT5 query — TM-score and LDDT — are refused at the point of asking instead of reported as empty columns. **Foldseek is not run in CI**, so this is a test of CloneOne's side of the interface, not of Foldseek |
| The AlphaFold DB lookup | `internally-tested` | Added 1 January 2027. Covered entirely by stubs: the network is blocked in `tests/science/`, and `tests/network/test_science_runs_offline.py` holds that the offline structure path touches no socket and that a refused accession reaches none. The destination is asserted where it is decided rather than by contacting it. No live response from EMBL-EBI is checked by any test, so a change to their endpoint would not be caught here — which is why the per-residue confidence is read from the model file and not from the lookup's own fields |

Every ExPASy comparison above is one implementation of a published method
against another implementation of the same method. That is the strongest
evidence available for a number this project delegates, and it is still not
evidence that the method is right — which is exactly what the second pKa set
demonstrates rather than argues: the pI agrees to 0.005 across implementations
and moves by up to 0.344 across sets.

What is still missing — a published monoisotopic mass, and a measured value of
any kind for any of these numbers — is recorded in
`docs/protein_production/feature_gap_matrix.csv`. For the four reference
proteins a measured pI is not straightforwardly obtainable: the vendored
records are precursors, signal peptide included, and that molecule does not
exist to be focused on a gel.

**Nothing in the structure section has a wet-lab anchor, and two of its states
are the weakest in the table.** A Foldseek hit is the only thing in CloneOne's
protein section that is empirical rather than inferred — a protein in the PDB
was expressed, purified and solved by somebody — and it is empirical about a
*relative*, not about the construct on screen. No output of this section
predicts that a protein will express, fold or stay soluble.

### Codon translation, after it was made to cache

On 20 December 2026 translation and ORF analysis stopped asking Biopython to
translate every codon individually and began reusing the answer per distinct
codon (`cloneone/services/codon_translation.py`). The anchor for both tools is
unchanged, because the change moved no table and wrote no new one: Biopython
still performs every translation against NCBI's published codes.

What `tests/science/test_codon_translation_equivalence.py` adds is **not** a
second external anchor. It compares the cached path against Biopython called
directly — the same implementation, so by this file's own rule it is internal
consistency, not an outside authority. Its value is specific and narrow: a
cache that disagreed with what it caches would be invisible to the
ground-truth tests, which call the cached path and so would be checking the
cache against itself. All 3,375 IUPAC codons were compared under 11 genetic
codes, exhaustively rather than by sampling, because the input space is small
enough to be.

A cache that faithfully reproduced a *wrong* table would pass that file
completely. What would catch it is
`tests/science/test_translation_ground_truth.py`, against the qualifiers NCBI
curators deposited, which is the division of labour intended.

### Variant consequence classification

On 20 December 2026 `cloneone/legacy/mutation_tools.py` — which decides whether a variant is
synonymous, missense, nonsense, start-loss, stop-loss, an in-frame indel or a
frameshift, and which assigns the review priority shown beside it — gained
`tests/science/test_mutation_consequences.py`. Before that date the whole
chain, reached from the verification workbench, was executed **zero times** by
the test suite.

What those tests anchor against is **the standard genetic code read by hand**,
not an outside program. Each expectation is a literal worked out from the
published table and written into the test, with the fixture's codons spelled
out in a comment so a reader can check the arithmetic. By this file's rule
that is stronger than internal consistency — no expectation is produced by the
code under test, or by translating at assertion time — but weaker than a
comparison against an independent implementation, which nothing here claims.
Whether Biopython renders NCBI's tables correctly remains anchored separately,
in `tests/science/test_translation_ground_truth.py`.

The tests were also checked for vacuity rather than assumed non-vacuous:
seventeen deliberate mutations of the classifier were run against them and
sixteen failed the suite. The seventeenth changed no behaviour at all -- it
dropped a redundant `abs()` -- so it is counted as unkillable rather than as a
pass. That is recorded because "the tests pass" means nothing about code this
file is willing to vouch for unless the tests can be shown to fail when the
code is wrong.

Two limits stated plainly. The classifier reports a **sequence** consequence
and infers nothing about protein function — a missense call is not a claim
that the protein is impaired. And the comparison indexes the observed sequence
by reference coordinates, so downstream of an indel the two are no longer in
register; what it reports there is the consequence of the event it was handed,
not a re-alignment.

### The sequence primitives, under generative testing

On 21 December 2026 the shared primitives — complement, reverse,
reverse-complement, translation, and the 0-based/1-based coordinate
conversions — gained property tests over generated input
(`tests/science/test_sequence_properties.py`,
`tests/test_coordinate_properties.py`).

These are **not** an anchor and establish nothing about which residue a codon
specifies. What they establish is that the operations behave like the
mathematics they claim to be: involutions compose to the identity, length is
preserved, the alphabet is closed under complement, every ambiguity code
survives a round trip with its count intact, and an unsupported symbol is
named rather than silently removed. That last one is the historical defect in
this file's own record — cleaning that deleted ambiguity codes — restated as a
property that cannot be satisfied by accident.

The reason this is worth separating from the ground-truth files: an operation
can satisfy every property here and still translate against the wrong table,
and a wrong table is caught only in
`tests/science/test_translation_ground_truth.py`, against NCBI's deposited
qualifiers. The properties cover the *alphabet*; the anchors cover the
*answer*. Twelve deliberate mutations were run against the properties and all
twelve failed the suite.

### Nucleic-acid thermodynamics

Shared by `primer_design`, `rna_expression_cloning` and
`rna_final_construct_validation`. The parameter tables are `externally-anchored`
to SantaLucia & Hicks (2004) Table 1 term by term; the melting temperatures are
`cross-checked` against Biopython's independent implementation of the same
parameter set.

The folding itself is anchored outside the project. Yeast tRNA-Phe folds into
its cloverleaf, all 21 base pairs in the right place, at −23.4 kcal/mol against
the −22.3 mfold 3.0 publishes for the same molecule; the acceptor stem is scored
stack by stack exactly as mfold prints its own working (−3.4, −2.4, −1.5, −1.3,
−1.1, totalling −9.7). Both are held by `tests/test_rna_structure.py`. This is
the strongest external anchor in the project after the GenBank translations,
because it compares a whole predicted structure rather than a single number.

What the model does not do is recorded in `docs/SCIENTIFIC_LIMITS.md`: coaxial
stacking across a single intervening mismatch, the measured 2×2 internal-loop
table, the logarithmic multibranch term, and pseudoknots, which the Zuker and
Stiegler recurrences cannot express. It does carry the measured triloop,
tetraloop and hexaloop table and flush coaxial stacking.

Two other documents described this model as weaker than it is, and were
corrected on 19 December 2026: `THIRD_PARTY_NOTICES.md` stated that tRNA-Phe
*does not* fold into its cloverleaf, and the parameter module listed the
tetraloop table and coaxial stacking as absent. Both predated the work that
added them. They are noted here because a validation file is worth no more than
the accuracy of the documents it summarises.

Two melting-temperature rules established for oligonucleotides now refuse inputs
outside that range rather than returning a plausible number for a whole plasmid
(`tests/science/test_domain_limits.py`). A refusal is part of a method's
validity, not a failure of it.

## 3. Methods CloneOne cites but does not run

Several tools cite published predictors in their references. Citing a method as
the state of the art is not running it, and nothing in CloneOne runs these:

- **SignalP 6.0** and **DeepLoc 2.0** (`protein_targeting`, `protein_analysis`)
- **InterPro** and **NCBI CDD** (`protein_analysis`)
- **AUGUSTUS** (`eukaryotic_sequence_analysis`)
- **AlphaFold 2 itself**, as a program (`protein_analysis`). CloneOne reads
  models AlphaFold has already published and runs no structure prediction. See
  section 2.

**Foldseek has moved out of this list.** It was cited here and not run; the
structure-evidence section now runs it, as a program the person installed, when
they ask for a search. Its outputs are `delegated`, not cited — see section 2.

Where a tool reports signal peptides, localisation or domains, the value comes
from CloneOne's own motif logic or from an annotation the user supplied, and is
labelled accordingly through `cloneone/core/contracts.py`'s `EvidenceKind`. The
licence position on bundling any of these is in
`docs/protein_production/third_party_licensing.md`; several cannot be bundled at
all.

## 4. What this file does not establish

- **No independent peer review.** Nobody outside this project has reviewed the
  science. The ground-truth tests compare against published references, which is
  not the same as a qualified reviewer agreeing the method suits the purpose.
- **No benchmark against other software.** The folding is compared against
  values mfold 3.0 *published* for one molecule, which is not the same as
  running mfold, ViennaRNA, ProtParam or EMBOSS on a shared dataset and
  comparing distributions. No such benchmark exists here.
- **No wet-lab outcomes.** Nothing here has been checked against an experiment.
  No cloning efficiency, expression yield, editing rate or purification
  recovery is predicted or claimed.
- **Coverage is per output, not per tool.** A tool marked
  `externally-anchored` has at least one anchored output; its other outputs may
  be `internally-tested`. Section 2 covers the tools where that gap is widest.

## Keeping this file true

This file is hand-written and would drift the moment a tool was added, renamed
or retired. `tests/test_validation_status.py` holds it to the repository:

- every tool in `cloneone/data/public_tools.json` has a row here, and every row
  names a tool that is still in the registry;
- every state claimed is one the "How to read the states" table defines, and
  every state defined is claimed by at least one tool;
- every test file named as evidence exists;
- the count in the prose, the rows in the table and the size of the registry
  agree.

**What no test can check is whether a state is deserved.** Nothing can decide
that `externally-anchored` is the right word for a given tool; a reader has to.
The tests catch the claim that has quietly stopped corresponding to anything,
which is the failure that actually happens.

All seven ways of breaking the file were tried against those tests before they
were kept.

Last reviewed against the repository: 19 December 2026, commit `93a6738`.
