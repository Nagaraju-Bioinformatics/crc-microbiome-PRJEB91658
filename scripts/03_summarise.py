"""Stage 4: turn fastp and Kraken2 output into tables and figures.

Usage: python scripts/03_summarise.py OUT_DIR
Tables (OUT_DIR/tables):
  qc_summary.csv              reads, quality and filtering for each run
  classification_summary.csv  classified, unclassified, human and microbial read pairs
  genus_read_pairs.csv        read pairs per genus (rows) and run (columns), keyed by NCBI taxid
  species_read_pairs.csv      the same for species
  genus_relative_abundance.csv  share of microbial read pairs assigned to a genus
Figures (OUT_DIR/figures): read_fate.png, genus_composition.png
Without Kraken2 results only qc_summary.csv is written.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

out = Path(sys.argv[1])
tables, figures = out / "tables", out / "figures"
HUMAN = 9606
DOMAINS = {2: "bacteria", 2157: "archaea", 10239: "viruses"}

qc_runs = sorted(p.name for p in (out / "qc_done").iterdir())
runs = sorted(p.name for p in (out / "done").iterdir())        # also classified by Kraken2
if not qc_runs:
    sys.exit("No finished runs to summarise")
meta = pd.read_csv(tables / "my_runs.tsv", sep="\t").set_index("run_accession")


# The gut database holds bacteria and archaea only: human and viral shares were not measured, so leave them blank
settings = dict(x.split("\t", 1) for x in (tables / "versions_and_settings.tsv").read_text().splitlines() if "\t" in x)
gut_database = settings.get("database", "").startswith("gut_")


def read_report(path):
    """Kraken2 report -> one row per taxon, with the domain-level taxon it sits under."""
    r = pd.read_csv(path, sep="\t", header=None, dtype={4: int},
                    names=["percent", "clade", "direct", "rank", "taxid", "name"])
    r["depth"] = (r.name.str.len() - r.name.str.lstrip().str.len()) // 2
    r["name"] = r.name.str.strip()
    domain, stack = [], []
    for depth, taxid in zip(r.depth, r.taxid):
        stack = stack[:depth] + [taxid]
        domain.append(next((DOMAINS[t] for t in stack if t in DOMAINS), None))
    r["domain"] = domain
    return r


qc, cls, genus, species = [], [], {}, {}
names = {}
for run in qc_runs:
    j = json.loads((out / "fastp" / f"{run}.fastp.json").read_text())
    b, a = j["summary"]["before_filtering"], j["summary"]["after_filtering"]
    f = j["filtering_result"]
    qc.append(dict(
        run_accession=run, raw_read_pairs=b["total_reads"] // 2, kept_read_pairs=a["total_reads"] // 2,
        kept_percent=100 * a["total_reads"] / b["total_reads"],
        raw_q30_percent=100 * b["q30_rate"], kept_q30_percent=100 * a["q30_rate"],
        gc_percent=100 * a["gc_content"], duplication_percent=100 * j["duplication"]["rate"],
        low_quality_reads=f["low_quality_reads"], too_short_reads=f["too_short_reads"],
        ena_read_count=int(meta.loc[run, "ena_read_count"]),
        matches_ena=b["total_reads"] == int(meta.loc[run, "ena_read_count"]),
    ))
    if run not in runs:
        continue

    r = read_report(out / "kraken2" / f"{run}.report.txt")
    unclassified = int(r.loc[r["rank"] == "U", "clade"].sum())
    classified = int(r.loc[r["rank"] == "R", "clade"].sum())
    total = unclassified + classified
    row = dict(run_accession=run, read_pairs=total, classified_pairs=classified,
               classified_percent=100 * classified / total, unclassified_percent=100 * unclassified / total,
               human_percent=100 * r.loc[r.taxid == HUMAN, "clade"].sum() / total)
    for taxid, label in DOMAINS.items():
        row[f"{label}_percent"] = 100 * r.loc[r.taxid == taxid, "clade"].sum() / total
    if gut_database:
        row["human_percent"] = row["viruses_percent"] = None
    cls.append(row)

    microbes = r[r.domain.notna()]
    names.update(zip(microbes.taxid, microbes.name))
    for code, store in (("G", genus), ("S", species)):
        x = microbes[microbes["rank"] == code]
        store[run] = x.set_index("taxid")["clade"]

qc = pd.DataFrame(qc)
qc.round(3).to_csv(tables / "qc_summary.csv", index=False)
bad = qc.loc[~qc.matches_ena, "run_accession"].tolist()
print(f"Quality control summarised for {len(qc_runs)} run(s)")
print("Raw read totals match ENA for every run" if not bad else f"CHECK: read totals differ from ENA for {', '.join(bad)}")
if not runs:
    sys.exit(0)
cls = pd.DataFrame(cls)
cls.round(3).to_csv(tables / "classification_summary.csv", index=False)


def wide(store):
    t = pd.DataFrame(store).reindex(columns=runs).fillna(0).astype(int)
    t = t.loc[t.sum(axis=1).sort_values(ascending=False, kind="stable").index]
    t.insert(0, "name", [names[i] for i in t.index])
    t.index.name = "taxid"
    return t


g, s = wide(genus), wide(species)
g.to_csv(tables / "genus_read_pairs.csv")
s.to_csv(tables / "species_read_pairs.csv")
rel = g.drop(columns="name")
rel = 100 * rel / rel.sum()
rel.round(4).assign(name=g["name"]).set_index("name", append=True).to_csv(tables / "genus_relative_abundance.csv")

# ---------------------------------------------------------------- figures
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8, "legend.frameon": False})
h = 1.5 + 0.24 * len(runs)
y = range(len(runs))

fig, ax = plt.subplots(figsize=(7.2, max(h, 2.2)), layout="constrained")
c = cls.set_index("run_accession").loc[runs]
human = c.human_percent.astype(float).fillna(0)
other = c.classified_percent - human
left = 0
parts = [(other, "#2a6fbb", "", "Classified" if gut_database else "Classified, not human"),
         (human, "#e08a1e", "///", "Human"),
         (c.unclassified_percent, "#c9c9c9", "", "Unclassified")]
if gut_database:
    parts.pop(1)
for values, colour, hatch, label in parts:
    ax.barh(y, values, left=left, color=colour, hatch=hatch, edgecolor="white", linewidth=0.5, label=label)
    left = left + values
ax.set(yticks=list(y), yticklabels=runs, xlim=(0, 100), xlabel="Share of filtered read pairs (%)")
ax.invert_yaxis()
fig.legend(loc="outside upper center", ncols=3)
fig.savefig(figures / "read_fate.png", dpi=300)
plt.close(fig)

TOP = 10
top = rel.mean(axis=1).sort_values(ascending=False).index[:TOP]
plot = rel.loc[top].T
plot.columns = [g.loc[i, "name"] for i in top]
if len(rel) > TOP:
    plot["All other genera"] = 100 - plot.sum(axis=1)
colours = ["#2a6fbb", "#e08a1e", "#3d9970", "#b5423c", "#7b5ea7", "#8c6d4f", "#d678a8", "#7f9a2f", "#2fa3b5", "#4a4a4a", "#d9d9d9"]
hatches = ["", "", "", "", "", "///", "///", "///", "///", "///", ""]
fig, ax = plt.subplots(figsize=(7.2, max(h + 0.3, 2.6)), layout="constrained")
left = 0
for i, name in enumerate(plot.columns):
    grey = name == "All other genera"
    ax.barh(y, plot[name], left=left, color=colours[-1] if grey else colours[i], hatch="" if grey else hatches[i],
            edgecolor="white", linewidth=0.5, label=name)
    left = left + plot[name]
ax.set(yticks=list(y), yticklabels=runs, xlim=(0, 100), xlabel="Share of microbial read pairs assigned to a genus (%)")
ax.invert_yaxis()
leg = fig.legend(loc="outside right upper")
for t in leg.get_texts():
    if t.get_text() != "All other genera":
        t.set_style("italic")
fig.savefig(figures / "genus_composition.png", dpi=300)
plt.close(fig)

print(f"Kraken2 summarised for {len(runs)} run(s): {len(g)} genera, {len(s)} species")
