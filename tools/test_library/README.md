# CloneOne test library and tool sweep

Two scripts. The first writes a CloneOne library you can open in CloneOne for Mac;
the second drives every tool in the app over that library and records what happened.

## Build the library

```bash
.venv/bin/python tools/test_library/build_library.py [DESTINATION]
```

The default destination is `../CloneOne_Test_Library`. The script writes a real
library layout (`Sequence Library/<project>/<folder>/<file>`), a
`TEST_LIBRARY_MANIFEST.json`, and then self-checks every feature annotated `CDS`:
each must be divisible by three, start with ATG, end on a stop codon and carry no
internal stop. The build prints any that are not, so a tool's complaint about the
library is never the library's fault.

To use it, open CloneOne for Mac and point it at the destination folder.

## Sweep the tools

```bash
RUN_HOME=/tmp/cloneone-sweep-home \
  .venv/bin/python tools/test_library/run_tools.py \
  ../CloneOne_Test_Library /tmp/results.json [route,route,...]
```

This opens a real `MainWindow` on the library and, for each case, goes through the
app's own path: the toolbar's `toolRequested` signal, the tool pane, the tool's own
screen, its real settings widgets, its real Run button and its real Save buttons.
No service function is called directly. `RUN_HOME` keeps the run away from your real
`~/Documents` and `~/Library`. Qt runs offscreen.

Pass a comma-separated list of routes to limit the sweep; omit it to run everything.

`results.json` holds, per case: the notice bar's level and text, the Run bar's state,
every result table's row count and first row, every metric row, every sequence box,
and one entry per Save button with the file it produced or the reason it did not.

## What is in the library

| Project | Holds |
|---|---|
| 01 Prokaryotic expression (E. coli) | pET-28a, pGEX-4T-1, pUC19, pBAD, a minimal ori+marker backbone, a finished pET-28a–EGFP construct, EGFP/KanR/sodA/viral-RBD inserts |
| 02 Mammalian expression (HEK293, CHO) | pcDNA3.1, lentiviral pLVX, a finished CMV–insulin construct, an INS locus with 3 exons and 2 GT–AG introns, the same locus unannotated, its spliced cDNA, mouse and orthologous CDSs |
| 03 Insect expression (Sf9, Sf21, High Five) | pFastBac1, an Sf9-codon-built secreted CDS |
| 04 Yeast expression (S. cerevisiae, K. phaffii) | pYES2, pPICZα, secreted and cytosolic CDSs |
| 05 Plant expression (A. thaliana) | pCAMBIA binary vector, a 2-exon gene, a minus-strand gene |
| 06 RNA work | mRNA transcript, pre-miRNA hairpin, sgRNA, U6-shRNA cassette, tRNA, 5S rRNA, lncRNA, siRNA strands, an RNA gene on the minus strand |
| 07 CRISPR and genome engineering | a Cas9/sgRNA vector, a GC-rich human target, an E. coli chromosomal target, an FRT-flanked donor |
| 08 Verification and sequencing | the construct to verify, reads tiling the insert at 2x, partial reads, a read with one substitution |
| 09 Proteins | annotated GenPept records with signal peptide/propeptide/disulfide features, a targeting-motif probe, plain protein FASTA |
| 10 Primers and oligos | cloning, sequencing and qPCR primers; a background genome for specificity screens |
| 11 Edge cases | IUPAC ambiguity, no start codon, crowded stops, a 6-base ORF, mixed case, a CDS across a circular origin, RNA written with T |

Sequences marked REFERENCE in `parts.py` are published element sequences. Everything
else is CONSTRUCTED: well-formed and host-biased, built for this library, not copied
from a database record. Vector backbones are padded with annotated filler.
