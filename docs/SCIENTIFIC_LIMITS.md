# Known scientific limits

What CloneOne's calculations deliberately do not do, why, and what it would
take to close each gap. Every entry here is a decision, not an oversight:
the module concerned says the same thing in its own words, and a test holds
the behaviour so it cannot change without someone noticing.

An audit should start here. A limit that is listed, measured and tested is
a limit; one that is not listed is a bug.

| Added | Area | What is missing | What it costs |
|---|---|---|---|
| 2026-11-22 | Recombineering | arm uniqueness is checked in the loaded record only | a 3 kb locus cannot show that an arm is unique in a 4.6 Mb chromosome |
| 2026-11-22 | RNA folding | coaxial stacking across a single mismatch | unquantified; flush stacking is implemented |
| 2026-11-22 | RNA folding | the measured 2×2 internal loop table | a tandem G·A loop reads less stable than it is |
| 2026-11-21 | Codon optimization | a documented host codon-frequency table | the preferred-codon map is CloneOne's own heuristic |
| 2026-11-21 | Keyword matching | a keyword glued to other letters is not found | `bla` inside *blaTEM* is missed; a missed category is reported as missing |

---

## RNA folding: coaxial stacking across a mismatch

**Where.** `cloneone/services/rna_structure.py`, `loop_terms` and the
multibranch and exterior terms of `_fold`.

**What is there.** Flush coaxial stacking — two helices with no base
between them — in both the search and the energy function, following the
recursions in the supporting information to Mathews et al., *PNAS*
101:7287–7292 (2004).

**What is missing.** Coaxial stacking where the two helices are parted by
one unpaired base. Mathews 2004 implements it as terms VM7–VM10, WM5 and
WM6, and those need two parameter tables — RNAstructure's `coaxstack` and
`tstackcoax` — which are in neither Mathews 2004 nor Lu, Turner & Mathews
(2006), the two papers CloneOne's parameters come from. The ordinary
terminal-mismatch table is not a substitute for them and has not been
pressed into service as one.

**What it costs.** Not quantified. With everything else in place, yeast
tRNA-Phe folds correctly without it, so the term is not load-bearing for
multibranch RNA in general; it will matter most for junctions whose helices
are parted by a single base.

**To close it.** Obtain the two tables from the Turner laboratory — they
publish parameters for this use — and add the VM7–VM10, WM5 and WM6 terms.
Do not take them from RNAstructure (GPL) or ViennaRNA (its own licence):
either would undo the licence position the November 2026 audit established.

## RNA folding: the 2×2 internal loop table

**Where.** `cloneone/services/rna_structure.py`, `_internal`.

**What is missing.** Turner's measured "periodic table" of tandem
non-canonical pairs. A 2×2 loop is scored by the general "others" row of
Lu 2006 Table 6 instead.

**What it costs.** A 2×2 loop with a tandem G·A pair is measured at −2.87
kcal/mol (Mathews 2004, Table 6, 5′G closure); the general row gives it
about −1.0. Such loops therefore read less stable than they are.

**To close it.** The table is printed in Mathews et al. (2004) Table 6 and
Lu et al. (2006) Table 4. Both are scans and would need careful
transcription: ten mismatch columns by four closing pairs, with footnoted
exceptions.

## Codon optimization: the preferred-codon map

**Where.** `cloneone.legacy.expression_tools.PREFERRED`.

**What is missing.** A documented, measured codon-usage table for each
host. The map is CloneOne's own heuristic.

**What it costs.** Optimized sequences are reasonable but are not what a
host's measured codon bias would give. The interface says so where the
choice is made, and `ASSET_PROVENANCE.md` records it.

**To close it.** Supply a published codon-usage table per host and cite it.

## Keyword matching: no partial words

**Where.** `cloneone/services/keyword_match.py`.

**What is missing.** Matching a keyword inside a longer word. Keywords are
matched at word edges only.

**What it costs.** `bla` inside *blaTEM* is not recognised as a marker.
The alternative — substring matching — read *nat* inside "terminator" and
*lac* inside "galactosidase", which is worse: a category invented from
three letters inside another word cannot be seen, while a missed one is
reported as missing and can be added by hand.

**To close it.** Add the longer forms to the keyword lists as they come up.

## Recombineering: uniqueness is only as wide as the record

**Where.** `cloneone/services/recombineering.py`, `occurrences` and the
arm and verification-primer checks in `_check`.

**What is there.** Every arm and every verification primer is counted
against the record the design was made from, on both strands, and a second
match is reported as a warning.

**What is missing.** A search against the whole chromosome. The record
loaded is usually a locus of a few kilobases, and an arm unique in 3 kb is
not thereby unique in 4.6 Mb. CloneOne ships no genome and sends nothing
to a server, so there is nothing wider to search.

**What it costs.** A repeated element just outside the loaded window —
an IS element, a paralogue, a ribosomal operon — is not seen, and the
fragment could recombine somewhere else. The checks say "in this record"
in those words, so the scope is never overstated, but a design taken from
a short locus has had a correspondingly short check.

**To close it.** Load the whole chromosome as the record: the same checks
then run against all of it, and the arithmetic does not change. A
convenience for searching one design against a second, separately chosen
genome record would make that easier and has not been built.

