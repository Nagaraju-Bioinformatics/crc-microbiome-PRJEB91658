#!/usr/bin/env bash
# Genome stages for runs that have passed quality control in scripts/run_pipeline.sh:
#   metaSPAdes -> bowtie2 -> MetaBAT2 -> CheckM2 -> GTDB-Tk -> skani -> Prokka -> DefenseFinder -> tables -> R figures
#
# Usage: bash scripts/run_genomes.sh [config.env] [run accession ...]
#   With no accessions it takes every run that has passed quality control.
# Safe to restart: finished stages are skipped.
# A stage whose reference data is missing is skipped and written to tables/stage_status.tsv.
set -euo pipefail
cd "$(dirname "$0")/.."
CONFIG="${1:-config.env}"; [ $# -gt 0 ] && shift
source "$CONFIG"
[ -n "${ENV_ROOT:-}" ] || ENV_ROOT="$(conda info --base)/envs"

G="$OUT/genomes"
mkdir -p "$G" "$OUT"/{logs,tables,figures}
log="$OUT/logs/genomes_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$log") 2>&1
note() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
tool() { local e="$ENV_ROOT/$1/bin"; shift; env PATH="$e:$PATH" "$@"; }     # run a command from one environment
status() { printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" >> "$OUT/tables/stage_status.tsv"; }
printf 'run_accession\tstage\tstatus\tdetail\n' > "$OUT/tables/stage_status.tsv"

if [ $# -gt 0 ]; then runs="$*"; else runs="$(ls "$OUT/qc_done")"; fi
for run in $runs; do
  [ -e "$OUT/qc_done/$run" ] || { echo "$run has not been through run_pipeline.sh" >&2; exit 1; }
  d="$G/$run"; mkdir -p "$d/bins"
  t1="$OUT/trimmed/${run}_trimmed_1.fastq.gz"; t2="$OUT/trimmed/${run}_trimmed_2.fastq.gz"

  # ---- filtered reads, remade from the raw files if they were deleted
  if [ ! -e "$d/binned.done" ] && [ ! -s "$t2" ]; then
    note "$run: filtering reads again"
    python scripts/02_download.py "$run" "$OUT/tables/my_runs.tsv" "$OUT/raw"
    fastp -i "$OUT/raw/${run}_1.fastq.gz" -I "$OUT/raw/${run}_2.fastq.gz" -o "$t1" -O "$t2" \
      --detect_adapter_for_pe --trim_poly_g -q "$MIN_QUALITY" -l "$MIN_LENGTH" -w "$THREADS" \
      -j /dev/null -h /dev/null 2> "$OUT/logs/$run.fastp_again.log"
  fi

  # ---- assembly
  if [ ! -s "$d/contigs.fa" ]; then
    if [ "${ASSEMBLY_READ_PAIRS:-0}" -gt 0 ]; then      # a random subset, for small computers
      note "$run: taking a random $ASSEMBLY_READ_PAIRS read pairs"
      for m in 1 2; do
        tool crc-mags seqkit sample -j "$THREADS" -2 -s 11 -n "$ASSEMBLY_READ_PAIRS" "$OUT/trimmed/${run}_trimmed_$m.fastq.gz" -o "$d/subset_$m.fastq.gz" 2> "$OUT/logs/$run.subset_$m.log"
      done
    fi
    a1="$t1"; a2="$t2"; opt=""
    [ -s "$d/subset_2.fastq.gz" ] && { a1="$d/subset_1.fastq.gz"; a2="$d/subset_2.fastq.gz"; }
    [ "${ERROR_CORRECTION:-yes}" = no ] && opt="--only-assembler"
    note "$run: metaSPAdes"
    # PYTHONPATH lets SPAdes find its own helper file on locked-down systems
    tool crc-mags env PYTHONPATH="$ENV_ROOT/crc-mags/bin" metaspades.py $opt -1 "$a1" -2 "$a2" -o "$d/spades" \
      -t "$THREADS" -m "$ASSEMBLY_MEMORY_GB" > "$OUT/logs/$run.metaspades.log"
    # short contig names: Prokka rejects names over 37 characters
    awk -v r="$run" '/^>/{print ">" r "_c" ++n; next} {print}' "$d/spades/contigs.fasta" > "$d/contigs.tmp"
    pairs="${ASSEMBLY_READ_PAIRS:-0}"; [ "$pairs" -gt 0 ] || pairs=all
    echo "read pairs assembled: $pairs; error correction: ${ERROR_CORRECTION:-yes}" > "$d/assembly_settings.txt"
    mv "$d/contigs.tmp" "$d/contigs.fa"
    rm -r "$d/spades"; rm -f "$d"/subset_?.fastq.gz
  fi
  status "$run" metaSPAdes done "$(grep -c '>' "$d/contigs.fa") contigs; $(cat "$d/assembly_settings.txt")"

  # ---- map the reads back, then bin
  if [ ! -e "$d/binned.done" ]; then
    note "$run: mapping reads to contigs"
    tool crc-mags bowtie2-build -q --threads "$THREADS" "$d/contigs.fa" "$d/index"
    tool crc-mags bowtie2 -p "$THREADS" -x "$d/index" -1 "$t1" -2 "$t2" 2> "$OUT/logs/$run.bowtie2.log" \
      | tool crc-mags samtools sort -@ "$THREADS" -m 500M -o "$d/mapped.bam" -
    tool crc-mags jgi_summarize_bam_contig_depths --outputDepth "$d/depth.txt" "$d/mapped.bam" 2> "$OUT/logs/$run.depth.log"
    note "$run: MetaBAT2"
    tool crc-mags metabat2 -i "$d/contigs.fa" -a "$d/depth.txt" -o "$d/bins/$run.bin" -m 1500 -t "$THREADS" --seed 1 \
      > "$OUT/logs/$run.metabat2.log"
    rm -f "$d/mapped.bam" "$d"/index.*.bt2*
    touch "$d/binned.done"
  fi
  [ "${KEEP_TRIMMED:-no}" = yes ] || rm -f "$t1" "$t2"
  nbins=$(find "$d/bins" -name '*.fa' | wc -l | tr -d ' ')
  status "$run" MetaBAT2 done "$nbins bins"
  if [ "$nbins" -eq 0 ]; then
    for s in CheckM2 GTDB-Tk "skani species names" Prokka DefenseFinder; do status "$run" "$s" "not run" "no bins recovered"; done
    continue
  fi

  # ---- genome quality
  if [ -z "${CHECKM2_DB:-}" ]; then
    status "$run" CheckM2 "not run" "CHECKM2_DB is not set"
  else
    if [ ! -s "$d/checkm2/quality_report.tsv" ]; then
      note "$run: CheckM2"
      low=""; [ "${CHECKM2_LOWMEM:-no}" = yes ] && low="--lowmem"
      tool crc-checkm2 checkm2 predict $low -i "$d/bins" -x fa -o "$d/checkm2" -t "$THREADS" \
        --database_path "$CHECKM2_DB" --force > "$OUT/logs/$run.checkm2.log" 2>&1 || true
    fi
    if [ -s "$d/checkm2/quality_report.tsv" ]; then status "$run" CheckM2 done ""
    else status "$run" CheckM2 failed "see logs/$run.checkm2.log"; fi
  fi

  # ---- taxonomy
  if [ -z "${GTDBTK_DATA:-}" ]; then
    status "$run" GTDB-Tk "not run" "GTDBTK_DATA is not set"
  else
    if [ ! -e "$d/gtdbtk.done" ]; then
      note "$run: GTDB-Tk"
      tool crc-gtdbtk env GTDBTK_DATA_PATH="$GTDBTK_DATA" gtdbtk classify_wf --genome_dir "$d/bins" -x fa \
        --out_dir "$d/gtdbtk" --cpus "$THREADS" > "$OUT/logs/$run.gtdbtk.log" 2>&1 && touch "$d/gtdbtk.done" || true
    fi
    if [ -e "$d/gtdbtk.done" ]; then status "$run" GTDB-Tk done ""
    else status "$run" GTDB-Tk failed "see logs/$run.gtdbtk.log"; fi
  fi

  # ---- closest reference genome, a light stand-in for GTDB-Tk
  if [ -z "${REFERENCE_GENOMES:-}" ]; then
    status "$run" "skani species names" "not run" "REFERENCE_GENOMES is not set"
  else
    if [ ! -s "$d/skani.tsv" ]; then
      note "$run: skani"
      find "$REFERENCE_GENOMES" -name '*.fa' | sort > "$d/references.txt"
      tool crc-mags skani dist -t "$THREADS" --rl "$d/references.txt" -q "$d"/bins/*.fa -o "$d/skani.tmp" > "$OUT/logs/$run.skani.log" 2>&1 \
        && mv "$d/skani.tmp" "$d/skani.tsv" || true
    fi
    if [ -s "$d/skani.tsv" ]; then status "$run" "skani species names" done "$(wc -l < "$d/references.txt" | tr -d ' ') reference genomes"
    else status "$run" "skani species names" failed "see logs/$run.skani.log"; fi
  fi

  # ---- is each bin one species? Classify its contigs with the Kraken2 database
  if [ -s "$DB_DIR/hash.k2d" ] && [ "${RUN_KRAKEN2:-yes}" = yes ]; then
    if [ ! -e "$d/contig_check.done" ]; then
      note "$run: contig check"
      mapping=""; [ "$MEMORY_MAPPING" = yes ] && mapping="--memory-mapping"
      mkdir -p "$d/contig_check"
      for fa in "$d"/bins/*.fa; do
        mag="$(basename "$fa" .fa)"
        kraken2 --db "$DB_DIR" --threads "$THREADS" $mapping --confidence "$CONFIDENCE" \
          --output "$d/contig_check/$mag.out" --report "$d/contig_check/$mag.report" "$fa" 2>> "$OUT/logs/$run.contig_check.log"
      done
      touch "$d/contig_check.done"
    fi
    status "$run" "contig check (mixed bins)" done "$DB_NAME"
  else
    status "$run" "contig check (mixed bins)" "not run" "no Kraken2 database"
  fi

  # ---- annotation and defence systems, one genome at a time
  for fa in "$d"/bins/*.fa; do
    mag="$(basename "$fa" .fa)"
    if [ ! -s "$d/prokka/$mag/$mag.gff" ]; then
      note "$mag: Prokka"
      tool crc-prokka prokka --outdir "$d/prokka/$mag" --prefix "$mag" --locustag "$(echo "$mag" | tr '.' '_')" \
        --cpus "$THREADS" --metagenome --force --quiet "$fa" > "$OUT/logs/$mag.prokka.log" 2>&1 || true
    fi
    if [ -d "$DEFENSE_MODELS" ] && [ ! -e "$d/defense/$mag/finished" ]; then
      note "$mag: DefenseFinder"
      tool crc-defense defense-finder run -o "$d/defense/$mag" --models-dir "$DEFENSE_MODELS" -w "$THREADS" \
        --skip-model-version-check "$fa" > "$OUT/logs/$mag.defensefinder.log" 2>&1 && touch "$d/defense/$mag/finished" || true
    fi
  done
  ok=$(find "$d/prokka" -name '*.gff' 2>/dev/null | wc -l | tr -d ' ')
  if [ "$ok" -eq "$nbins" ]; then status "$run" Prokka done "$ok genomes"
  else status "$run" Prokka failed "$ok of $nbins genomes annotated; see logs"; fi
  ok=$(find "$d/defense" -name finished 2>/dev/null | wc -l | tr -d ' ')
  if [ -d "$DEFENSE_MODELS" ]; then
    if [ "$ok" -eq "$nbins" ]; then status "$run" DefenseFinder done "$ok genomes"
    else status "$run" DefenseFinder failed "$ok of $nbins genomes checked; see logs"; fi
  else status "$run" DefenseFinder "not run" "no models in $DEFENSE_MODELS"; fi
done

note "Genome tables"
python scripts/04_genome_tables.py "$OUT"
note "R analysis and figures"
tool crc-r Rscript scripts/05_analysis.R "$OUT"
cat "$OUT/tables/stage_status.tsv"
note "Done. Log: $log"
