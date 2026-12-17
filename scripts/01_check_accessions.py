"""Stage 1: check an accession list against the ENA record before downloading.

Usage: python scripts/01_check_accessions.py ACCESSIONS METADATA OUT_DIR
Writes OUT_DIR/my_runs.tsv and OUT_DIR/my_run_issues.csv.
Stops with an error if a run cannot be processed at all.
"""
import sys
from pathlib import Path

import pandas as pd

acc_file, meta_file, out_dir = map(Path, sys.argv[1:4])
out_dir.mkdir(parents=True, exist_ok=True)

lines = [x.split("#")[0].strip() for x in acc_file.read_text().splitlines()]
wanted = [x for x in lines if x]
meta = pd.read_csv(meta_file, sep="\t", dtype=str, keep_default_na=False)

issues = []          # (run, severity, what)
for run in sorted({r for r in wanted if wanted.count(r) > 1}):
    issues.append((run, "stop", "listed more than once"))
for run in wanted:
    if run not in set(meta.run_accession):
        issues.append((run, "stop", "not a run in this study"))

mine = meta[meta.run_accession.isin(wanted)].copy()
for r in mine.itertuples():
    if not r.fastq_ftp:
        issues.append((r.run_accession, "stop", "ENA has no FASTQ files for this run"))
    elif len(r.fastq_ftp.split(";")) != 2:
        issues.append((r.run_accession, "stop", "does not have exactly two FASTQ files"))
    if r.library_layout != "PAIRED":
        issues.append((r.run_accession, "stop", "not paired-end"))
    if r.flag_repeat_sequencing == "True":
        issues.append((r.run_accession, "note", f"participant {r.participant_code} was sequenced twice in this study"))
    if r.flag_low_depth == "True":
        issues.append((r.run_accession, "note", f"low depth: {int(r.ena_read_count):,} reads"))
    if r.flag_very_deep == "True":
        issues.append((r.run_accession, "note", f"very deep: {int(r.ena_read_count):,} reads, slow to process"))
for code, g in mine.groupby("participant_code"):
    if len(g) > 1:
        issues.append((";".join(g.run_accession), "note", f"same participant ({code}) appears twice in your list: not independent"))

mine.to_csv(out_dir / "my_runs.tsv", sep="\t", index=False)
table = pd.DataFrame(issues, columns=["run_accession", "severity", "issue"])
table.to_csv(out_dir / "my_run_issues.csv", index=False)

size = sum(int(b) for s in mine.fastq_bytes if s for b in s.split(";")) / 1e9
print(f"{len(wanted)} accessions listed, {len(mine)} found, {mine.participant_code.nunique()} participants, {size:.1f} GB to download")
print("library batches:", mine.library_batch.value_counts().to_dict())
for run, severity, what in issues:
    print(f"  [{severity}] {run}: {what}")
if (table.severity == "stop").any():
    sys.exit("Fix the [stop] items in the accession list, then run this again.")
