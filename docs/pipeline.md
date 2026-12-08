# Methods in detail

Every command below is run by [`scripts/run_pipeline.sh`](../scripts/run_pipeline.sh). Outputs are written to `results/` (or `$OUT_DIR`).

| # | Step | Command (abridged) | Main output |
|---|---|---|---|
| 0 | Provenance | tool `--version` calls | `stats/software_versions.tsv` |
| 1 | Raw-read QC | `fastqc R1 R2` | `qc/raw/*_fastqc.{html,zip}` |
| 2 | Trimming | `fastp --detect_adapter_for_pe --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 -q 20 -u 40 -l 50` | `trimmed/*.trim.fastq.gz`, `qc/fastp_report.{html,json}` |
| 3 | Trimmed-read QC | `fastqc trimmed R1 R2` | `qc/trimmed/` |
| 4 | Reference index | `bwa index`, `samtools faidx` (skipped if present) | `*.bwt *.pac *.ann *.amb *.sa *.fai` |
| 5 | Alignment | `bwa mem -R @RG … \| samtools fixmate -m \| samtools sort \| samtools markdup` | `bam/<sample>.markdup.bam` + `.bai`, `stats/markdup.txt` |
| 6 | Alignment QC | `samtools flagstat`, `samtools coverage`, `samtools depth -a` | `stats/flagstat.txt`, `stats/coverage.tsv`, `stats/depth_summary.tsv` |
| 7 | Calling | `bcftools mpileup -a AD,DP \| bcftools call -mv --ploidy 1 \| bcftools norm -f ref` | `vcf/<sample>.raw.vcf.gz` + index |
| 8 | Filtering | `bcftools filter -i 'QUAL>=30 && INFO/DP>=10'`, `bcftools stats` | `vcf/<sample>.filtered.vcf.gz`, `stats/vcf_stats.txt` |
| 9 | Reporting | `python scripts/analyze_vcf.py` | `tables/`, `figures/`, `summary.json`, README/DATA blocks |

## Design decisions

- **Random rather than head-of-file subsampling.** The first reads of a FASTQ come from the first tiles of the flow cell and can be systematically lower in quality. `seqtk sample` with the same seed on R1 and R2 draws a random subset while keeping mates paired.
- **Sliding-window trimming in fastp.** `--cut_right` trims a read once a 4-base window falls below mean Q20 (equivalent to Trimmomatic `SLIDINGWINDOW:4:20`). `-q 20 -u 40` is a separate *read-level* filter: a read is discarded if more than 40 % of its bases are below Q20.
- **Duplicates marked, not removed.** The BAM keeps every read; `samtools depth/coverage` and `bcftools mpileup` skip flagged duplicates by default.
- **Haploid model.** `--ploidy 1` prevents the caller from reporting heterozygous genotypes, which are not biologically meaningful in a clonal bacterial isolate.
- **Normalised indels.** `bcftools norm -f` left-aligns indels so that the same event is always written the same way.
- **Thresholds as parameters.** `MIN_QUAL` and `MIN_DP` are environment variables; the Colab notebook includes a sensitivity table showing how the call set changes across thresholds.

## Glossary

- **Phred quality (Q):** Q = −10·log10(P_error). Q20 = 1 % error, Q30 = 0.1 %.
- **MAPQ:** confidence that a read is placed at the correct genomic position.
- **QUAL (VCF):** Phred-scaled confidence that the site is truly variant.
- **INFO/DP:** number of reads covering the variant site.
- **Ts/Tv:** ratio of transitions (A↔G, C↔T) to transversions among SNPs. Random errors give about 0.5; real mutation spectra are usually higher. With few SNPs the ratio is noisy.
