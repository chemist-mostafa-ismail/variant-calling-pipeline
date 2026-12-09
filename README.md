# Short-Read Variant Calling Pipeline — FASTQ → Filtered VCF

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/chemist-mostafa-ismail/variant-calling-pipeline/blob/main/notebooks/variant_calling_pipeline.ipynb)
![Bash](https://img.shields.io/badge/Bash-pipeline-4EAA25?logo=gnubash&logoColor=white)
![Python](https://img.shields.io/badge/Python-reporting-3776AB?logo=python&logoColor=white)
![Bioconda](https://img.shields.io/badge/tools-bioconda-44A833)
![License: MIT](https://img.shields.io/badge/License-MIT-lightgrey.svg)

A reproducible, end-to-end workflow for calling small variants (SNPs and indels) from paired-end Illumina reads: quality control, adapter and quality trimming, alignment, duplicate marking, haploid variant calling, filtering and automated reporting in Python. It is applied to a public whole-genome dataset of an evolved *Escherichia coli* clone from the Long-Term Evolution Experiment (LTEE), aligned to its ancestral reference genome, REL606.

> **Scope.** This is an educational analysis of public data. No new sequencing was performed and no variant was validated experimentally. See [Limitations](#limitations).

---

## Pipeline

```mermaid
flowchart LR
    A[Paired-end FASTQ<br/>ENA, MD5-verified] --> B[FastQC<br/>raw reads]
    A --> C[fastp<br/>adapter + quality trim]
    C --> D[FastQC<br/>trimmed reads]
    R[Reference FASTA<br/>NC_012967.1] --> E[bwa index<br/>samtools faidx]
    C --> F[BWA-MEM<br/>alignment]
    E --> F
    F --> G[samtools fixmate → sort<br/>→ markdup → index]
    G --> H[flagstat · coverage · depth]
    G --> I[bcftools mpileup → call<br/>ploidy 1 → norm]
    I --> J[bcftools filter<br/>QUAL ≥ 30, DP ≥ 10]
    J --> K[bcftools stats]
    J --> L[Python report<br/>tables · figures · README]
```

A step-by-step description is in [`docs/pipeline.md`](docs/pipeline.md).

## Repository layout

```text
variant-calling-pipeline/
├── README.md                 ← you are here (results section is auto-generated)
├── DATA.md                   ← data provenance (auto-filled from the download manifest)
├── environment.yml           ← conda / mamba environment
├── scripts/
│   ├── download_data.sh      ← fetch reads + reference, verify MD5, subsample
│   ├── run_pipeline.sh       ← FASTQ → filtered VCF (one command)
│   └── analyze_vcf.py        ← tables, figures, summary.json, README/DATA update
├── notebooks/
│   └── variant_calling_pipeline.ipynb   ← documented Google Colab run
├── docs/pipeline.md          ← methods in detail
├── data/metadata/            ← download manifest (raw data are not committed)
└── results/                  ← QC reports, VCFs, statistics, tables, figures
```

## Quick start

**Option A — Google Colab (no installation).** Click the *Open in Colab* badge and choose *Runtime → Run all*. A full run takes about 20–30 minutes on the free tier.

**Option B — local Linux / macOS / WSL.**

```bash
git clone https://github.com/chemist-mostafa-ismail/variant-calling-pipeline.git
cd variant-calling-pipeline
mamba env create -f environment.yml && conda activate variant-calling

bash scripts/download_data.sh SRR2584863 400000 42      # accession, read pairs, seed
bash scripts/run_pipeline.sh data/raw/SRR2584863_R1.fastq.gz data/raw/SRR2584863_R2.fastq.gz \
     data/ref/reference.fasta SRR2584863 4               # R1, R2, reference, sample, threads
python scripts/analyze_vcf.py                            # tables, figures, README/DATA update
```

Filtering thresholds can be changed without editing code: `MIN_QUAL=50 MIN_DP=15 bash scripts/run_pipeline.sh ...`

## Data

| | |
|---|---|
| Reads | ENA run **SRR2584863**: paired-end Illumina whole-genome sequencing of an evolved *E. coli* clone from the LTEE (Tenaillon *et al.*, 2016) |
| Reference | **NC_012967.1**: *E. coli* B str. REL606, complete genome (4,629,812 bp), the LTEE ancestor |
| Subsampling | A random subset of read pairs (default 400,000; `seqtk sample`, fixed seed) keeps the run fast on free cloud hardware |

Accessions, checksums, instrument, read counts and download date are recorded automatically in [`DATA.md`](DATA.md).

## Methods

| Step | Tool | Key settings | Rationale |
|---|---|---|---|
| Read QC | FastQC | raw and trimmed reads | Check base quality, adapter content and GC profile before and after trimming |
| Trimming | fastp | PE adapter auto-detection; 3′ sliding window 4 bp, mean Q ≥ 20; reads < 50 bp discarded | Remove adapter and low-quality sequence that cause misalignment and false calls |
| Alignment | BWA-MEM | read group `ID/SM/PL` set | Standard aligner for 70 bp – 1 kb Illumina reads |
| BAM processing | samtools | `fixmate -m` → `sort` → `markdup` → `index` | PCR/optical duplicates are marked so they do not inflate support for a variant |
| Alignment QC | samtools | `flagstat`, `coverage`, `depth -a` | Mapping rate, pairing, duplication, mean depth and breadth of coverage |
| Variant calling | bcftools | `mpileup` → `call -mv --ploidy 1` → `norm -f` | Multiallelic caller; haploid model because bacteria carry one chromosome copy; indels left-aligned |
| Filtering | bcftools | `QUAL ≥ 30` and `INFO/DP ≥ 10` | Remove low-confidence and low-support calls |
| Reporting | Python | pandas, matplotlib | Variant tables, Ts/Tv, distributions, automatic README update |

**Software versions used in the reported run** (recorded automatically):

<!-- VERSIONS:START -->
| Software | Version |
|---|---|
| fastqc | 0.13.0 |
| fastp | 1.4.0 |
| bwa | 0.7.19-r1273 |
| samtools | 1.25 |
| bcftools | 1.25 |
| python | 3.15.2 |
| pandas | 3.1.2 |
| matplotlib | 3.11.2 |
<!-- VERSIONS:END -->

## Results

<!-- RESULTS:START -->
_Auto-generated by `scripts/analyze_vcf.py` on 2026-12-09 01:56 UTC · sample `SRR2584863`._

| Metric | Value |
|---|---|
| Read pairs analysed (before → after trimming) | 400,000 → 331,331 |
| Bases ≥ Q30 (before → after trimming) | 81.65% → 94.35% |
| Reads mapped | 100.0% |
| Properly paired | 98.15% |
| Duplicate reads (marked) | 0.27% |
| Mean depth (duplicates excluded) | 18.99× |
| Genome covered ≥ 1× / ≥ 10× | 99.85% / 94.22% |
| Raw variant records | 28 |
| Filtered variants (QUAL ≥ 30, DP ≥ 10) | **25** (20 SNPs, 5 indels) |
| Ts/Tv of filtered SNPs | 0.33 |

<p align="center">
  <img src="results/figures/qual_distribution.png" width="49%" alt="QUAL distribution">
  <img src="results/figures/dp_distribution.png" width="49%" alt="Depth distribution">
</p>
<p align="center"><img src="results/figures/variants_along_genome.png" width="95%" alt="Filtered variants along the genome"></p>

<details><summary><b>All 25 filtered variants</b></summary>

| Position | REF | ALT | Type | QUAL | DP |
|---:|---|---|---|---:|---:|
| 9,972 | `T` | `G` | SNP | 225 | 25 |
| 263,235 | `G` | `T` | SNP | 211 | 16 |
| 281,923 | `G` | `T` | SNP | 225 | 18 |
| 377,000 | `T` | `G` | SNP | 211 | 15 |
| 433,359 | `C` | `CT` | indel | 225 | 26 |
| 473,901 | `C` | `CCG` | indel | 228 | 13 |
| 648,692 | `C` | `T` | SNP | 225 | 18 |
| 1,331,794 | `C` | `A` | SNP | 225 | 12 |
| 1,733,343 | `G` | `A` | SNP | 225 | 29 |
| 2,333,538 | `A` | `AT` | indel | 225 | 20 |
| 2,407,766 | `A` | `C` | SNP | 201 | 26 |
| 2,446,984 | `A` | `C` | SNP | 225 | 32 |
| 2,618,472 | `G` | `T` | SNP | 217 | 27 |
| 2,665,639 | `A` | `T` | SNP | 225 | 21 |
| 2,999,330 | `G` | `A` | SNP | 225 | 27 |
| 3,339,313 | `A` | `C` | SNP | 225 | 28 |
| 3,401,754 | `C` | `A` | SNP | 225 | 26 |
| 3,481,820 | `A` | `G` | SNP | 225 | 16 |
| 3,488,669 | `A` | `C` | SNP | 225 | 13 |
| 3,901,455 | `A` | `AC` | indel | 188 | 10 |
| 3,909,807 | `G` | `T` | SNP | 225 | 29 |
| 4,100,183 | `A` | `G` | SNP | 225 | 21 |
| 4,201,958 | `A` | `C` | SNP | 225 | 17 |
| 4,431,393 | `TGG` | `T` | indel | 228 | 21 |
| 4,616,538 | `A` | `C` | SNP | 225 | 28 |

</details>
<!-- RESULTS:END -->

### Interpretation

<!-- ✍️ WRITE THIS SECTION YOURSELF, from your own run, in 3–5 sentences:
     1. Was the data good enough? (Q30 before/after trimming, mapping %, mean depth)
     2. What do the QUAL and DP plots show? (where the removed calls sit relative to the thresholds)
     3. Is the number of filtered variants plausible for an evolved clone vs. its own ancestor, and why?
     Delete this comment when done. -->

## Limitations

- **Educational analysis of public data.** No variant was confirmed by an orthogonal method (e.g., Sanger sequencing).
- **Subsampled run.** Only a random subset of read pairs was analysed, so depth (and sensitivity) is lower than with the full run.
- **Hard filters only.** Calls are filtered on QUAL and depth; no strand-bias, mapping-quality, allele-balance or region-based filters were applied.
- **One sample, one caller, no truth set.** Results were not benchmarked against a second caller (e.g., FreeBayes, GATK) or a curated mutation list.
- **Small variants only.** Insertion-sequence (IS) element movements, large deletions and other structural variants, which are common in the LTEE, are not detected by this approach.
- **No functional annotation.** Variants are not yet assigned to genes or predicted effects.

## Next steps

- Annotate variants with **SnpEff** against the REL606 annotation and summarise affected genes.
- Compare **bcftools** with **FreeBayes** and with **breseq**, the standard tool for mutation identification in microbial evolution experiments (it also detects IS-element insertions), and report concordance.
- Run all clones of the same LTEE population and track mutation accumulation over generations.
- Port the shell script to **Snakemake** or **Nextflow** with per-step containers.

## References and acknowledgements

- Tenaillon O. *et al.* (2016). Tempo and mode of genome evolution in a 50,000-generation experiment. *Nature* 536, 165–170.
- Data Carpentry, *Data Wrangling and Processing for Genomics*: the source of the idea to use this LTEE dataset for teaching variant calling.
- Chen S. *et al.* (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34(17), i884–i890.
- Li H. (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997.
- Danecek P. *et al.* (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10(2), giab008.
- Andrews S. (2010). FastQC: a quality control tool for high throughput sequence data. Babraham Bioinformatics.

## License

Code is released under the [MIT License](LICENSE). Sequencing data and the reference genome belong to their original submitters and are used under the terms of ENA and NCBI.
