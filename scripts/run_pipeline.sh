#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh — paired-end Illumina reads -> QC -> trimming -> alignment ->
#                   duplicate marking -> haploid variant calling -> filtered VCF
#
# Usage:
#   bash scripts/run_pipeline.sh R1.fastq.gz R2.fastq.gz reference.fasta [SAMPLE] [THREADS]
#
# Optional environment variables:
#   OUT_DIR   output directory            (default: results)
#   MIN_QUAL  minimum variant QUAL         (default: 30)
#   MIN_DP    minimum read depth INFO/DP   (default: 10)
#
# Requires: fastqc, fastp, bwa, samtools, bcftools (see environment.yml)
# =============================================================================
set -euo pipefail

R1="${1:?R1 FASTQ missing}"
R2="${2:?R2 FASTQ missing}"
REF="${3:?reference FASTA missing}"
SAMPLE="${4:-sample}"
THREADS="${5:-2}"

OUT="${OUT_DIR:-results}"
MIN_QUAL="${MIN_QUAL:-30}"
MIN_DP="${MIN_DP:-10}"

log() { printf '\n[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

for t in fastqc fastp bwa samtools bcftools; do
  command -v "$t" >/dev/null 2>&1 || die "'$t' not found in PATH (see environment.yml)"
done
for f in "$R1" "$R2" "$REF"; do [[ -s "$f" ]] || die "input not found or empty: $f"; done

mkdir -p "$OUT"/{qc/raw,qc/trimmed,trimmed,bam,vcf,stats,logs}
TR1="$OUT/trimmed/${SAMPLE}_R1.trim.fastq.gz"
TR2="$OUT/trimmed/${SAMPLE}_R2.trim.fastq.gz"
BAM="$OUT/bam/${SAMPLE}.markdup.bam"
START=$(date +%s)

# --- 0. Software versions (provenance) ----------------------------------------
{
  printf 'tool\tversion\n'
  printf 'fastqc\t%s\n'   "$(fastqc --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)"
  printf 'fastp\t%s\n'    "$(fastp --version 2>&1 | awk '{print $2}')"
  printf 'bwa\t%s\n'      "$( (bwa 2>&1 || true) | awk '/^Version/{print $2}')"
  printf 'samtools\t%s\n' "$(samtools --version | awk 'NR==1{print $2}')"
  printf 'bcftools\t%s\n' "$(bcftools --version | awk 'NR==1{print $2}')"
} > "$OUT/stats/software_versions.tsv"

# --- 1. Raw read QC -----------------------------------------------------------
log "1/8  FastQC — raw reads"
fastqc -q -t "$THREADS" --outdir "$OUT/qc/raw" "$R1" "$R2"

# --- 2. Adapter + quality trimming ---------------------------------------------
# Auto-detect PE adapters; sliding-window 3' trim (4 bp window, mean Q<20);
# discard reads < 50 bp; discard reads with >40% bases below Q20.
log "2/8  fastp — adapter and quality trimming"
fastp -i "$R1" -I "$R2" -o "$TR1" -O "$TR2" \
      --detect_adapter_for_pe \
      --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 \
      --qualified_quality_phred 20 --unqualified_percent_limit 40 \
      --length_required 50 \
      --thread "$THREADS" \
      --html "$OUT/qc/fastp_report.html" --json "$OUT/qc/fastp_report.json" \
      2> "$OUT/logs/fastp.log"

# --- 3. Trimmed read QC -------------------------------------------------------
log "3/8  FastQC — trimmed reads"
fastqc -q -t "$THREADS" --outdir "$OUT/qc/trimmed" "$TR1" "$TR2"

# --- 4. Reference indexing (skipped if already indexed) ------------------------
log "4/8  Indexing reference"
[[ -s "${REF}.bwt" ]] || bwa index "$REF" 2> "$OUT/logs/bwa_index.log"
[[ -s "${REF}.fai" ]] || samtools faidx "$REF"

# --- 5. Alignment, mate fixing, sorting, duplicate marking ---------------------
# fixmate -m adds the mate tags that markdup needs; duplicates are MARKED, not
# removed, and are ignored downstream by samtools depth/coverage and bcftools.
log "5/8  BWA-MEM alignment -> fixmate -> sort -> markdup"
bwa mem -t "$THREADS" -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" "$REF" "$TR1" "$TR2" \
    2> "$OUT/logs/bwa_mem.log" \
  | samtools fixmate -m -@ "$THREADS" - - \
  | samtools sort -@ "$THREADS" -T "$OUT/bam/${SAMPLE}.tmp" - \
  | samtools markdup -@ "$THREADS" -f "$OUT/stats/markdup.txt" - "$BAM"
samtools index "$BAM"

# --- 6. Alignment statistics ----------------------------------------------------
log "6/8  Alignment statistics"
samtools flagstat -@ "$THREADS" "$BAM" > "$OUT/stats/flagstat.txt"
samtools coverage "$BAM" > "$OUT/stats/coverage.tsv"
samtools depth -a "$BAM" \
  | awk -v OFS='\t' '{s+=$3; n++; if($3>=10) c++}
                     END{print "metric","value"; print "positions",n;
                         printf "mean_depth\t%.2f\nfrac_ge_10x\t%.4f\n", s/n, c/n}' \
  > "$OUT/stats/depth_summary.tsv"
cat "$OUT/stats/flagstat.txt"

# --- 7. Variant calling (haploid) + indel normalisation -------------------------
log "7/8  bcftools mpileup | call (ploidy 1) | norm"
bcftools mpileup -Ou -f "$REF" -a FORMAT/AD,FORMAT/DP --max-depth 1000 "$BAM" \
  | bcftools call -mv --ploidy 1 -Ou \
  | bcftools norm -f "$REF" -Oz -o "$OUT/vcf/${SAMPLE}.raw.vcf.gz"
bcftools index -f "$OUT/vcf/${SAMPLE}.raw.vcf.gz"

# --- 8. Hard filtering + summary statistics -------------------------------------
log "8/8  Filtering: QUAL>=${MIN_QUAL} && INFO/DP>=${MIN_DP}"
bcftools filter -i "QUAL>=${MIN_QUAL} && INFO/DP>=${MIN_DP}" \
  -Oz -o "$OUT/vcf/${SAMPLE}.filtered.vcf.gz" "$OUT/vcf/${SAMPLE}.raw.vcf.gz"
bcftools index -f "$OUT/vcf/${SAMPLE}.filtered.vcf.gz"
bcftools stats -F "$REF" "$OUT/vcf/${SAMPLE}.filtered.vcf.gz" > "$OUT/stats/vcf_stats.txt"
printf 'parameter\tvalue\nsample\t%s\nmin_qual\t%s\nmin_dp\t%s\n' \
  "$SAMPLE" "$MIN_QUAL" "$MIN_DP" > "$OUT/stats/run_parameters.tsv"

N_RAW=$(bcftools view -H "$OUT/vcf/${SAMPLE}.raw.vcf.gz" | wc -l)
N_FLT=$(bcftools view -H "$OUT/vcf/${SAMPLE}.filtered.vcf.gz" | wc -l)
log "Done in $(( ($(date +%s) - START) / 60 )) min — raw variants: ${N_RAW} | filtered: ${N_FLT}"
echo "Next: python scripts/analyze_vcf.py"
