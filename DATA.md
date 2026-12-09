# Data provenance

Educational analysis of public data. No new sequencing was performed.

## Sources

- **Reads:** ENA / NCBI SRA run [SRR2584863](https://www.ebi.ac.uk/ena/browser/view/SRR2584863): paired-end Illumina whole-genome sequencing of an evolved *E. coli* clone from the Long-Term Evolution Experiment (Tenaillon *et al.*, *Nature* 2016).
- **Reference:** [NC_012967.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012967.1): *Escherichia coli* B str. REL606, complete genome, the ancestral strain of the LTEE (RefSeq assembly GCF_000017985.1).

## Record of the analysed data

Filled automatically from `data/metadata/manifest.tsv`, written by `scripts/download_data.sh` (ENA Portal API metadata, MD5-verified downloads).

<!-- DATA:START -->
| Item | Value |
|---|---|
| Organism (ENA) | *n/a* |
| Run accession | [SRR2584863](https://www.ebi.ac.uk/ena/browser/view/SRR2584863) |
| Instrument / layout | n/a / n/a |
| Read pairs in the full run | n/a |
| Read pairs used | 400,000, random sample with seqtk, seed 42 |
| FASTQ MD5 (R1 / R2) | `n/a` / `n/a` |
| Reference | NC_012967.1 Escherichia coli B str. REL606, complete sequence |
| Reference length | 4,629,812 bp |
| Reference MD5 | `c3c140bd136b729161459b8303200523` |
| Downloaded (UTC) | 2026-12-09 |
<!-- DATA:END -->

## What to expect, and why

- **Mapping rate** should be very high (> 95 %), because the sample and the reference are the same strain lineage.
- **Expected mean depth** ≈ read pairs × 2 × read length ÷ genome length. For 400,000 pairs of 150 bp reads that is about 26×, slightly less after trimming and duplicate removal.
- **Few variants are expected** (tens, not thousands): the clone descends from REL606 itself, so it differs only by mutations accumulated during the experiment.

## Reproducing the download

```bash
bash scripts/download_data.sh SRR2584863 400000 42   # accession, read pairs (or "all"), random seed
```

Raw FASTQ and reference files are written to `data/raw/` and `data/ref/` and are excluded from version control (see `.gitignore`).
