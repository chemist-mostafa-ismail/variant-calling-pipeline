#!/usr/bin/env bash
# =============================================================================
# download_data.sh — fetch the public reads and reference used in this project,
#                    verify checksums, randomly subsample read pairs, and record
#                    full provenance in data/metadata/manifest.tsv
#
# Usage:
#   bash scripts/download_data.sh [RUN_ACCESSION] [N_PAIRS|all] [SEED]
#
# Defaults: SRR2584863, 400000 read pairs, seed 42
# Requires: wget, md5sum, seqtk, gzip
# =============================================================================
set -euo pipefail

ACC="${1:-SRR2584863}"
N_PAIRS="${2:-400000}"
SEED="${3:-42}"
REF_ACC="NC_012967.1"          # E. coli B str. REL606, complete genome (ancestor of the LTEE)

RAW="data/raw"; REF_DIR="data/ref"; META="data/metadata"
mkdir -p "$RAW" "$REF_DIR" "$META"

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

for t in wget md5sum seqtk gzip; do
  command -v "$t" >/dev/null 2>&1 || die "'$t' not found in PATH (see environment.yml)"
done

# Download a URL, trying HTTPS first and FTP second (ENA serves both).
fetch() {
  local url="${1#*://}" out="$2"
  wget -q --tries=3 -c -O "$out" "https://${url}" || wget -q --tries=3 -c -O "$out" "ftp://${url}"
}

# ENA directory layout for a run accession (used only if the ENA API is unreachable).
ena_path() {
  local acc="$1" num="${1:3}" sub=""
  case "${#num}" in
    7) sub="/00${acc: -1}" ;;
    8) sub="/0${acc: -2}"  ;;
    9) sub="/${acc: -3}"   ;;
  esac
  echo "ftp.sra.ebi.ac.uk/vol1/fastq/${acc:0:6}${sub}/${acc}"
}

# -----------------------------------------------------------------------------
# 1) Run metadata from the ENA Portal API (URLs, MD5s, instrument, read counts)
# -----------------------------------------------------------------------------
FIELDS="scientific_name,instrument_model,library_layout,read_count,base_count,fastq_ftp,fastq_md5"
API="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${ACC}&result=read_run&fields=${FIELDS}&format=tsv"
ENA_TSV="$META/${ACC}_ena_filereport.tsv"

U1=""; U2=""; M1=""; M2=""
if wget -q --tries=3 -O "$ENA_TSV" "$API" && [[ $(wc -l < "$ENA_TSV") -ge 2 ]]; then
  log "ENA metadata retrieved for ${ACC}"
  field() { awk -F'\t' -v k="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==k) c=i} NR==2 && c{print $c}' "$ENA_TSV"; }
  IFS=';' read -ra URLS <<< "$(field fastq_ftp)"
  IFS=';' read -ra MD5S <<< "$(field fastq_md5)"
  for i in "${!URLS[@]}"; do
    case "${URLS[$i]}" in
      *_1.fastq.gz) U1="${URLS[$i]}"; M1="${MD5S[$i]:-}" ;;
      *_2.fastq.gz) U2="${URLS[$i]}"; M2="${MD5S[$i]:-}" ;;
    esac
  done
else
  log "ENA API unreachable — falling back to the standard ENA path (no checksum verification)"
  rm -f "$ENA_TSV"
  U1="$(ena_path "$ACC")/${ACC}_1.fastq.gz"
  U2="$(ena_path "$ACC")/${ACC}_2.fastq.gz"
fi
[[ -n "$U1" && -n "$U2" ]] || die "could not find paired FASTQ files for ${ACC}"

# -----------------------------------------------------------------------------
# 2) Download and verify the reads
# -----------------------------------------------------------------------------
F1="$RAW/${ACC}_full_1.fastq.gz"; F2="$RAW/${ACC}_full_2.fastq.gz"
verify() {
  local f="$1" m="$2"
  if [[ -n "$m" ]]; then
    echo "$m  $f" | md5sum -c --quiet - || die "checksum mismatch for $f (delete it and re-run)"
    log "  md5 OK  $(basename "$f")"
  fi
}
log "Downloading reads (this takes 1–3 min)"
fetch "$U1" "$F1"; verify "$F1" "$M1"
fetch "$U2" "$F2"; verify "$F2" "$M2"

# -----------------------------------------------------------------------------
# 3) Random subsampling (same seed on R1 and R2 keeps mates paired)
# -----------------------------------------------------------------------------
R1="$RAW/${ACC}_R1.fastq.gz"; R2="$RAW/${ACC}_R2.fastq.gz"
if [[ "$N_PAIRS" == "all" ]]; then
  log "Using all read pairs"
  mv -f "$F1" "$R1"; mv -f "$F2" "$R2"
else
  log "Randomly sampling ${N_PAIRS} read pairs (seqtk, seed ${SEED})"
  seqtk sample -s"$SEED" "$F1" "$N_PAIRS" | gzip -c > "$R1"
  seqtk sample -s"$SEED" "$F2" "$N_PAIRS" | gzip -c > "$R2"
  [[ "${KEEP_FULL:-0}" == "1" ]] || rm -f "$F1" "$F2"
fi
P1=$(( $(zcat "$R1" | wc -l) / 4 )); P2=$(( $(zcat "$R2" | wc -l) / 4 ))
[[ "$P1" -eq "$P2" ]] || die "R1 ($P1) and R2 ($P2) read counts differ"
log "Read pairs available for analysis: ${P1}"

# -----------------------------------------------------------------------------
# 4) Reference genome (version-locked accession)
# -----------------------------------------------------------------------------
REF="$REF_DIR/reference.fasta"
EFETCH="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${REF_ACC}&rettype=fasta&retmode=text"
ASM="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/017/985/GCF_000017985.1_ASM1798v1/GCF_000017985.1_ASM1798v1_genomic.fna.gz"
log "Downloading reference ${REF_ACC}"
if wget -q --tries=3 -O "$REF" "$EFETCH" && grep -q "^>${REF_ACC}" "$REF"; then
  REF_SRC="$EFETCH"
else
  wget -q --tries=3 -O "$REF.gz" "$ASM" && gunzip -f "$REF.gz"
  REF_SRC="$ASM"
fi
grep -q "^>${REF_ACC}" "$REF" || die "reference FASTA does not contain ${REF_ACC}"
REF_LEN=$(grep -v '^>' "$REF" | tr -d '\n\r' | wc -c)
REF_MD5=$(md5sum "$REF" | cut -d' ' -f1)
log "Reference length: ${REF_LEN} bp"

# -----------------------------------------------------------------------------
# 5) Provenance manifest (read by scripts/analyze_vcf.py to fill DATA.md)
# -----------------------------------------------------------------------------
ena() { [[ -f "$ENA_TSV" ]] && awk -F'\t' -v k="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==k) c=i} NR==2 && c{print $c}' "$ENA_TSV" || true; }
{
  printf 'key\tvalue\n'
  printf 'run_accession\t%s\n'      "$ACC"
  printf 'scientific_name\t%s\n'    "$(ena scientific_name)"
  printf 'instrument_model\t%s\n'   "$(ena instrument_model)"
  printf 'library_layout\t%s\n'     "$(ena library_layout)"
  printf 'run_read_pairs\t%s\n'     "$(ena read_count)"
  printf 'run_bases\t%s\n'          "$(ena base_count)"
  printf 'fastq_1_url\t%s\n'        "$U1"
  printf 'fastq_1_md5\t%s\n'        "$M1"
  printf 'fastq_2_url\t%s\n'        "$U2"
  printf 'fastq_2_md5\t%s\n'        "$M2"
  printf 'subsample_pairs\t%s\n'    "$N_PAIRS"
  printf 'subsample_seed\t%s\n'     "$SEED"
  printf 'pairs_used\t%s\n'         "$P1"
  printf 'reference_accession\t%s\n' "$REF_ACC"
  printf 'reference_header\t%s\n'   "$(head -n1 "$REF" | sed 's/^>//')"
  printf 'reference_length\t%s\n'   "$REF_LEN"
  printf 'reference_md5\t%s\n'      "$REF_MD5"
  printf 'reference_source\t%s\n'   "$REF_SRC"
  printf 'download_date_utc\t%s\n'  "$(date -u +%Y-%m-%d)"
} > "$META/manifest.tsv"
log "Provenance written to $META/manifest.tsv"
