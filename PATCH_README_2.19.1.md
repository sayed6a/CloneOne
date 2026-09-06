# CloneOne 2.19.1 Git patch

This update extends the CloneOne 2.19.0 Eukaryotic CDS & Transcript Analysis
tool. The distributable patch is a unified Git patch and is intended to be
applied from the root of an existing CloneOne 2.19.0 repository.

## Apply on macOS

```bash
cd /Users/sayedabdullah/Downloads/CloneOne
git status --short
git apply --check /Users/sayedabdullah/Downloads/CloneOne_v2.19.0_to_v2.19.1_eukaryotic_exon.patch
git apply /Users/sayedabdullah/Downloads/CloneOne_v2.19.0_to_v2.19.1_eukaryotic_exon.patch
python -m pip install -e ".[dev]"
python -m pytest -q
python -m cloneone.cli --version
```

The verified regression result for this patch is `408 passed` and the expected
CLI version is `CloneOne 2.19.1`.

Do not use `--reject` or force an application after a failed check. Preserve or
commit local work first, then request a patch tailored to the local branch if
the check reports overlapping changes.

## Scientific scope

- Annotated GenBank `CDS`, `mRNA`, `transcript` and grouped `exon` locations are
  listed as model-specific exon/intron architecture and joined in biological
  order.
- Unannotated genomic DNA receives only a bounded, two-strand, canonical GT-AG
  splice-site/ORF hypothesis screen. These rows are predictions, not confirmed
  exons, introns, transcripts or isoforms.
- GenPept `.gp/.gpt` protein records are parsed with their coordinate-assigned
  processing/PTM features when present.
- Mature peptide boundaries can generate an annotation-extracted peptide list.
  Modified residues, glycans and bonds are reported as chemical/connectivity
  changes and do not rewrite the primary amino-acid sequence.
- Translation remains manual after the user selects a joined CDS candidate.

CSV contains properties, coordinates, evidence and limitations without full
source sequences. FASTA appears only for a generated joined-exon sequence, a
manual translation or an annotation-extracted mature peptide.
