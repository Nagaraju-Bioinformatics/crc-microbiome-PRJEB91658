#!/usr/bin/env bash
# Core pipeline for every run in the accession list:
#   check list -> download + MD5 -> FastQC -> fastp -> FastQC -> Kraken2 -> MultiQC -> tables and figures
#
# Usage: bash scripts/run_pipeline.sh [config.env] [number of runs]
#   bash scripts/run_pipeline.sh config.env 2     test on the first two runs
#   bash scripts/run_pipeline.sh                  all runs
# Safe to stop and restart: finished runs are skipped.
# With RUN_KRAKEN2=no it stops after quality control; run it again later with yes to add Kraken2.
set -euo pipefail
cd "$(dirname "$0")/.."
CONFIG="${1:-config.env}"
LIMIT="${2:-0}"
source "$CONFIG"

RUN_KRAKEN2="${RUN_KRAKEN2:-yes}"
FASTQC_TRIMMED="${FASTQC_TRIMMED:-yes}"
zip_level=4; [ "${KEEP_TRIMMED:-no}" = yes ] || zip_level=1   # filtered reads that are deleted again need no strong compression

mkdir -p "$OUT"/{raw,trimmed,fastqc,fastp,kraken2,logs,qc_done,done,tables,figures}
log="$OUT/logs/pipeline_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$log") 2>&1
note() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

note "Config: $CONFIG"
if [ "$RUN_KRAKEN2" = yes ] && [ ! -s "$DB_DIR/hash.k2d" ]; then
  echo "No Kraken2 database in $DB_DIR. Run scripts/00_get_database.sh, or set RUN_KRAKEN2=no for quality control only." >&2; exit 1
fi

# What was used, so that the group can confirm that four result sets are compatible
{
  echo "item	value"
  echo "kraken2	$(kraken2 --version | head -1)"
  echo "fastp	$(fastp --version 2>&1)"
  echo "fastqc	$(fastqc --version 2>/dev/null)"
  echo "multiqc	$(multiqc --version 2>/dev/null)"
  echo "python	$(python --version)"
  echo "run_kraken2	$RUN_KRAKEN2"
  echo "database	$DB_NAME"
  echo "confidence	$CONFIDENCE"
  echo "minimum_hit_groups	$MIN_HIT_GROUPS"
  echo "min_quality	$MIN_QUALITY"
  echo "min_length	$MIN_LENGTH"
  echo "system	$(uname -sm)"
} > "$OUT/tables/versions_and_settings.tsv"

note "Checking the accession list"
python scripts/01_check_accessions.py "$ACCESSIONS" "$METADATA" "$OUT/tables"

mapping=""
[ "$MEMORY_MAPPING" = yes ] && mapping="--memory-mapping"

n=0
for run in $(tail -n +2 "$OUT/tables/my_runs.tsv" | cut -f1); do
  n=$((n + 1))
  if [ "$LIMIT" -gt 0 ] && [ "$n" -gt "$LIMIT" ]; then note "Stopping after $LIMIT run(s)"; break; fi
  if [ -e "$OUT/done/$run" ]; then note "$run: already finished"; continue; fi

  r1="$OUT/raw/${run}_1.fastq.gz"; r2="$OUT/raw/${run}_2.fastq.gz"
  t1="$OUT/trimmed/${run}_trimmed_1.fastq.gz"; t2="$OUT/trimmed/${run}_trimmed_2.fastq.gz"
  [ "$RUN_KRAKEN2" = no ] && [ -e "$OUT/qc_done/$run" ] && { note "$run: quality control already finished"; continue; }

  note "$run: download"
  python scripts/02_download.py "$run" "$OUT/tables/my_runs.tsv" "$OUT/raw"

  if [ ! -e "$OUT/qc_done/$run" ]; then
    note "$run: FastQC on raw reads"
    fastqc -q -t 2 --outdir "$OUT/fastqc" "$r1" "$r2"
  fi

  note "$run: fastp"
  fastp -i "$r1" -I "$r2" -o "$t1" -O "$t2" \
    --detect_adapter_for_pe --trim_poly_g -q "$MIN_QUALITY" -l "$MIN_LENGTH" -w "$THREADS" -z "$zip_level" \
    -j "$OUT/fastp/$run.fastp.json" -h "$OUT/fastp/$run.fastp.html" -R "$run" 2> "$OUT/logs/$run.fastp.log"

  if [ ! -e "$OUT/qc_done/$run" ]; then
    if [ "$FASTQC_TRIMMED" = yes ]; then
      note "$run: FastQC on trimmed reads"
      fastqc -q -t 2 --outdir "$OUT/fastqc" "$t1" "$t2"
    fi
    touch "$OUT/qc_done/$run"
  fi

  if [ "$RUN_KRAKEN2" = yes ]; then
    note "$run: Kraken2"
    kraken2 --db "$DB_DIR" --threads "$THREADS" $mapping --paired --gzip-compressed \
      --confidence "$CONFIDENCE" --minimum-hit-groups "$MIN_HIT_GROUPS" \
      --report "$OUT/kraken2/$run.report.txt" --output - "$t1" "$t2" 2> "$OUT/logs/$run.kraken2.log"
    touch "$OUT/done/$run"
  fi

  [ "${KEEP_TRIMMED:-no}" = yes ] || rm "$t1" "$t2"   # run_genomes.sh remakes them if needed
  [ "$KEEP_RAW" = yes ] || rm "$r1" "$r2"
  note "$run: finished"
done

note "MultiQC"
multiqc -q -f -o "$OUT/multiqc" "$OUT/fastqc" "$OUT/fastp" "$OUT/kraken2"
note "Tables and figures"
python scripts/03_summarise.py "$OUT"
note "Done. Log: $log"
