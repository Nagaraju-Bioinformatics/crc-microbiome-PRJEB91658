"""Compare the pipeline's answer on the synthetic reads with the known truth."""
import sys
from pathlib import Path

import pandas as pd

work = Path(sys.argv[1])
truth = pd.read_csv(work / "truth.tsv", sep="\t")
tables = work / "output" / "tables"
cls = pd.read_csv(tables / "classification_summary.csv").set_index("run_accession")
species = pd.read_csv(tables / "species_read_pairs.csv").set_index("taxid")
qc = pd.read_csv(tables / "qc_summary.csv").set_index("run_accession")

worst = 0
print(f"{'run':10}{'source':24}{'true %':>8}{'found %':>9}")
for t in truth.itertuples():
    if t.taxid == 0:
        label, found = "not in database", cls.loc[t.run, "unclassified_percent"]
    elif t.taxid == 9606:
        label, found = "human stand-in", cls.loc[t.run, "human_percent"]
    else:
        label, found = species.loc[t.taxid, "name"], 100 * species.loc[t.taxid, t.run] / cls.loc[t.run, "read_pairs"]
    worst = max(worst, abs(found - t.percent))
    print(f"{t.run:10}{label:24}{t.percent:8.1f}{found:9.2f}")

checks = {"every source within 1 percentage point of the truth": worst < 1,
          "raw read totals match the metadata": bool(qc.matches_ena.all()),
          "fastp removed the 2% low-quality pairs": bool(qc.kept_percent.between(97, 99).all()),
          "MultiQC report written": (work / "output/multiqc/multiqc_report.html").exists(),
          "figures written": all((work / "output/figures" / f).exists() for f in ("read_fate.png", "genus_composition.png"))}
for what, ok in checks.items():
    print("ok  " if ok else "FAIL", what)
print("largest error: %.2f percentage points" % worst)
sys.exit(0 if all(checks.values()) and not print("PASS") else "FAIL")
