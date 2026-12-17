"""Compare the genomes recovered from the mock community with the genomes it was made from.

Needs blastn on the PATH (the crc-prokka environment has it).
Usage: python test/check_mock.py GENOME_DIR WORK_DIR
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

genomes, work = Path(sys.argv[1]), Path(sys.argv[2])
out = work / "output"

owner, length = {}, {}
with open(work / "refs.fa", "w") as refs:
    for fa in sorted(genomes.glob("*.fa")):
        for line in open(fa):
            if line.startswith(">"):
                seq = line[1:].split()[0]
                owner[seq] = fa.stem
                refs.write(f">{seq}\n")
            else:
                refs.write(line)
                length[fa.stem] = length.get(fa.stem, 0) + len(line.strip())
subprocess.run(["makeblastdb", "-in", work / "refs.fa", "-dbtype", "nucl", "-out", work / "refs"], check=True, stdout=subprocess.DEVNULL)

rows = []
for fa in sorted(out.glob("genomes/*/bins/*.fa")):
    hits = subprocess.run(["blastn", "-task", "megablast", "-query", fa, "-db", work / "refs", "-perc_identity", "99", "-evalue", "1e-50",
                           "-outfmt", "6 qseqid sseqid qlen length sstart send bitscore"], check=True, capture_output=True, text=True).stdout
    h = pd.DataFrame([x.split("\t") for x in hits.splitlines()], columns="q s qlen length sstart send bits".split())
    h = h.astype(dict(qlen=int, length=int, sstart=int, send=int, bits=float))
    h["genome"] = h.s.map(owner)
    best = h.sort_values("bits", ascending=False).drop_duplicates("q")
    share = best.groupby("genome").qlen.sum()
    main = share.idxmax()
    covered = 0
    for _, g in h[(h.genome == main) & (h.length >= 500)].groupby("s"):
        end = 0
        for a, b in sorted((min(x, y), max(x, y)) for x, y in zip(g.sstart, g.send)):
            covered += max(0, b - max(a, end + 1) + 1)
            end = max(end, b)
    rows.append(dict(mag=fa.stem, matches=main, genome_recovered_percent=round(100 * covered / length[main], 2),
                     bases_from_that_genome_percent=round(100 * share[main] / share.sum(), 2)))
r = pd.DataFrame(rows)
r.to_csv(out / "tables/mock_truth_check.csv", index=False)
print(r.to_string(index=False))

k = pd.read_csv(out / "tables/species_read_pairs.csv").set_index("taxid")
t = pd.read_csv(work / "truth.tsv", sep="\t")
t["true_percent"] = 100 * t.read_pairs / t.groupby("run").read_pairs.transform("sum")
t["kraken2_percent"] = [100 * k.loc[x.taxid, x.run] / k[x.run].sum() for x in t.itertuples()]
print(t.round(2).to_string(index=False))
