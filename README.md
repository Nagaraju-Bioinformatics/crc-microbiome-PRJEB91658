# Gut microbiome and colorectal cancer: ENA PRJEB91658

Analysis of 25 of the 1,970 sequencing runs in the public study PRJEB91658, for a four-student group project. Start with [`REPORT.md`](REPORT.md) for the results, methods and limits.

**Who made this:** the code, analysis and reports were produced by Claude, an AI assistant, on 16 December 2026. A student in the group supplied the plan, corrected the work and decided how to report CheckM2.

| Folder or file | What it holds |
|---|---|
| `REPORT.md` and the PNG files beside it | Results, methods, tests and limits |
| `scripts/`, `envs/`, `config.env`, `test/` | The pipeline, its environments, settings and tests |
| `metadata/` | Run table for the whole study, and the lists used here |
| `results/tables/` | All result tables |
| `results/multiqc_report.html` | Quality report for all 25 runs. Download it, then open it in a browser |
| `results/per_run_reports.zip` | FastQC, fastp and Kraken2 reports and logs for each run |
| `genomes/` | Contigs and the 12 bins from ERR15198536, with Prokka and DefenseFinder output |
| `journal/` | Work log |
| `reflection/` | Reflective report |

Raw reads are not included. They are public, and `scripts/run_pipeline.sh` downloads them from ENA.

# The pipeline

Two scripts cover the whole analysis:

1. `run_pipeline.sh`: ENA download, FastQC, fastp, MultiQC, Kraken2.
2. `run_genomes.sh`: metaSPAdes, MetaBAT2, CheckM2, GTDB-Tk, Prokka, DefenseFinder, R analysis and figures.

**Status on 16 December 2026**

| Part | Tested on made-up data | Run on real study reads |
|---|---|---|
| Download, FastQC, fastp, MultiQC | Yes | Yes, 25 runs |
| Kraken2 | Yes | Yes, 25 runs, with the gut database. Standard-8 not tried |
| Batch comparison, human DNA check | No | Yes, 25 runs |
| skani species names, contig check | Yes | Yes, 1 run |
| GTDB names by genome comparison (`04b`) | No | Yes, 1 run |
| metaSPAdes, MetaBAT2, Prokka, DefenseFinder, R | Yes, mock community | Yes, 1 run (part of its reads) |
| CheckM2, GTDB-Tk | No, options checked only | No, reference data not available |

All of this was on Linux. Nothing has been run on a Mac. The download scripts for ready-made databases (`00_get_...`) have not been tested. The gut database builder has. Results are in `REPORT.md`.

## 1. Reads and taxonomy (your own computer)

```bash
conda env create -f envs/crc-pipeline.yml
conda activate crc-pipeline
bash test/run_test.sh                       # should end in PASS, about a minute
bash scripts/00_get_database.sh             # 5.5 GB download, once
# put your 25 accessions in metadata/my_accessions.txt, one per line
bash scripts/run_pipeline.sh config.env 2   # first two runs
bash scripts/run_pipeline.sh                # the rest
```

You can stop it at any time and run the last command again: finished runs are skipped and part-downloaded files resume.

Allow about 32 GB of disk for 25 raw runs and 8 GB for the database (13 GB while it unpacks). With `KEEP_RAW=no` in `config.env`, each run's raw reads are deleted once that run has finished. On a 2-core computer each run took about 8 minutes plus the download. If ENA is slow, start `python scripts/02b_prefetch.py output` in a second terminal to fetch the next runs in the background. `FASTQC_TRIMMED=no` saves a few more minutes per run.

**Cannot download the Standard-8 database?** Build the gut database instead. It uses 999 complete genomes (844 species) from ENA, so it needs no other site:

```bash
python scripts/00_build_gut_database.py database/gut_999_genomes 6     # 3.3 GB download, then about 20 minutes
```

Then set `DB_NAME`, `DB_DIR` and `REFERENCE_GENOMES` in `config.env` as its comments say. The finished database needs about 5 GB of memory. It holds no human, viral or fungal sequence, so those reads count as unclassified. The whole group must use the same database.

No Kraken2 database yet? Set `RUN_KRAKEN2=no` in `config.env` to do quality control first. Change it back to `yes` later and run the same command again.

## 2. Genomes (use a Linux server)

```bash
for f in envs/*.yml; do conda env create -f "$f"; done
conda activate crc-pipeline
bash scripts/00_get_genome_databases.sh config.env defense
bash scripts/00_get_genome_databases.sh config.env checkm2    # about 3 GB
bash scripts/00_get_genome_databases.sh config.env gtdbtk     # about 100 GB
# copy the two paths it prints into config.env, and set ASSEMBLY_MEMORY_GB and THREADS
bash scripts/run_genomes.sh config.env ERR15198536            # one run first
bash scripts/run_genomes.sh                                   # every run
```

**No server for GTDB-Tk?** Three options that need none:

- Set `REFERENCE_GENOMES` to the folder of genomes the gut database was built from. skani then names each bin that matches a reference species (at least 95% identity over at least half of the bin). This is not GTDB-Tk and can only recognise species in the reference set.
- Run `python scripts/04b_gtdb_by_ani.py OUT_DIR` with skani on the PATH. It compares the bins with the GTDB representatives in `metadata/gtdb_representatives.tsv` and writes `tables/gtdb_by_ani.csv`. Add the representatives of your own species to that list first, from https://gtdb.ecogenomic.org.
- Run GTDB-Tk itself on a free public website. `REPORT.md` has the steps.

If a database is missing, that stage is skipped and the rest still runs. `output/tables/stage_status.tsv` records what was done, skipped or failed for each run. Use it for the limitations section of your report.

## Before combining results

Everyone needs the same values in the GROUP block of `config.env`. Compare `output/tables/versions_and_settings.tsv` across the four students first. Tables are keyed by NCBI taxid, so they can be joined on that column.

`CONFIDENCE`, `MIN_HIT_GROUPS`, `MIN_QUALITY` and `MIN_LENGTH` are starting values chosen when this folder was made. They are not settings the group has agreed.

## Pipeline files

| Path | What it is |
|---|---|
| `config.env` | All settings |
| `metadata/ena_runs.tsv` | All 1,970 runs in the study, with problem flags |
| `metadata/proposed_allocation.csv` | A proposed 100 runs in four sets of 25 (A to D) |
| `metadata/my_accessions.txt` | The list the pipeline uses; currently proposed set A |
| `scripts/00_get_database.sh` | Downloads the Kraken2 database |
| `scripts/00_build_gut_database.py` | Builds the gut Kraken2 database from ENA genomes |
| `metadata/gut_reference_genomes.tsv`, `gut_taxonomy.tsv` | What goes into that database |
| `scripts/01_check_accessions.py` | Checks the list; stops on runs that cannot be processed |
| `scripts/02_download.py` | Downloads one run and verifies its MD5 sums |
| `scripts/02b_prefetch.py` | Optional: fetches the next runs in the background |
| `scripts/run_pipeline.sh` | Part 1: quality control and Kraken2 |
| `scripts/03_summarise.py` | Tables and quick charts for part 1 |
| `scripts/00_get_genome_databases.sh` | Reference data for part 2 |
| `scripts/run_genomes.sh` | Part 2: assembly to R figures |
| `scripts/04_genome_tables.py` | Assembly, genome and defence tables |
| `scripts/04b_gtdb_by_ani.py` | GTDB names by genome comparison, without GTDB-Tk |
| `scripts/05_analysis.R` | Data analysis and figures in R |
| `scripts/06_human_check.py` | Rough estimate of human DNA in each run |
| `envs/` | One conda environment per group of tools, because they conflict |
| `test/run_test.sh` | Quick synthetic test of part 1 |
| `test/make_mock_community.py`, `check_mock.py` | Mock community used to test part 2 |
| `journal/` | Dated work journal |

## What you get in `output/`

- `multiqc/multiqc_report.html`: quality reports for all runs on one page
- `tables/qc_summary.csv`: read pairs, quality and filtering per run
- `tables/classification_summary.csv`: classified, unclassified, human and microbial shares
- `tables/genus_read_pairs.csv`, `species_read_pairs.csv`, `genus_relative_abundance.csv`
- `figures/read_fate.png`, `figures/genus_composition.png`
- `tables/assembly_summary.csv`, `mag_summary.csv`, `defense_systems.csv`, `diversity.csv`
- `figures/R1` to `R6`: the R figures (R5, the ordination, needs four or more runs; R6 needs two batches)
- `tables/batch_comparison.csv`, `human_dna_check.csv`
- `genomes/RUN/`: contigs, recovered genomes, Prokka annotation and DefenseFinder output
- `logs/`: full log of every session

## Known traps

- FastQC 0.13 no longer accepts `-o`. The scripts use `--outdir`.
- DefenseFinder must be installed with Python 3.12, defense-finder 3.0.0 and macsyfinder 2.1.4 together. Without those pins, conda installed a combination that did not start.
- Prokka rejects contig names over 37 characters, which metaSPAdes can produce. The script shortens them.
- ENA's `read_count` counts single reads, not pairs. This was confirmed on ERR15198536: 16,917,314 reads are 8,458,657 pairs. The pipeline compares ENA's figure with the reads it finds and reports any mismatch.
- NovaSeq instruments write false runs of G at the end of short fragments. fastp normally spots NovaSeq data from the original read names, which ENA can replace, so the script turns poly-G trimming on explicitly.
- Kraken2 leaves many reads at genus level when species are too similar to separate, so genus shares are safer to compare than species shares.
