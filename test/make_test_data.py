"""Make a tiny SYNTHETIC dataset and Kraken2 database with a known answer.

The genomes are random DNA and the organisms are invented, so nothing here says
anything about the real study. It exists only to prove that the pipeline works.

Usage: python test/make_test_data.py WORK_DIR PORT
"""
import gzip
import hashlib
import random
import subprocess
import sys
from pathlib import Path

work, port = Path(sys.argv[1]), sys.argv[2]
rng = random.Random(20261216)
COMP = str.maketrans("ACGT", "TGCA")
ADAPTER = ("AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT")

# taxid, parent, rank, name
TAXA = [(1, 1, "no rank", "root"), (2, 1, "superkingdom", "Bacteria")]
GENOMES = {}
for i, genus in enumerate(["Testobacter", "Mockella", "Dummicoccus", "Fakibacillus"]):
    gid = 900000 + 10 * i
    TAXA.append((gid, 2, "genus", genus))
    TAXA.append((gid + 1, gid, "species", f"{genus} exempli"))
    GENOMES[gid + 1] = "".join(rng.choices("ACGT", k=120_000))
TAXA += [(2759, 1, "superkingdom", "Eukaryota"), (9605, 2759, "genus", "Homo"), (9606, 9605, "species", "Homo sapiens")]
GENOMES[9606] = "".join(rng.choices("ACGT", k=120_000))      # random DNA standing in for host reads

# run -> share of read pairs from each source; None = DNA that is not in the database
TRUTH = {"TEST0001": {900001: 50, 900011: 20, 900021: 10, 900031: 5, 9606: 5, None: 10},
         "TEST0002": {900001: 10, 900011: 10, 900021: 40, 900031: 15, 9606: 5, None: 20}}
PAIRS = 20_000


def mutate(seq):
    return "".join(rng.choice("ACGT") if rng.random() < 0.004 else b for b in seq)


def read_pair(genome):
    insert = rng.choice([100, 250, 300, 350, 400])            # 100 is shorter than a read: adapter shows
    start = rng.randrange(len(genome) - insert)
    frag = genome[start:start + insert]
    if rng.random() < 0.5:
        frag = frag.translate(COMP)[::-1]
    tail = "".join(rng.choices("ACGT", k=60))
    return [mutate((s + a + tail)[:150]) for s, a in zip((frag, frag.translate(COMP)[::-1]), ADAPTER)]


served = work / "served"
served.mkdir(parents=True, exist_ok=True)
rows = []
for run, shares in TRUTH.items():
    unknown = "".join(rng.choices("ACGT", k=120_000))
    sources = [t for t, pct in shares.items() for _ in range(PAIRS * pct // 100)]
    rng.shuffle(sources)
    mates = [[], []]
    for n, taxid in enumerate(sources):
        low = rng.random() < 0.02                              # 2% low-quality pairs for fastp to remove
        for m, seq in enumerate(read_pair(GENOMES[taxid] if taxid else unknown)):
            mates[m].append(f"@{run}.{n}/{m + 1}\n{seq}\n+\n{('#' if low else 'I') * len(seq)}\n")
    paths = []
    for m in (0, 1):
        p = served / f"{run}_{m + 1}.fastq.gz"
        with gzip.GzipFile(p, "wb", mtime=0) as f:
            f.write("".join(mates[m]).encode())
        paths.append(p)
    rows.append([run, f"P{run[-1]}", "PAIRED", str(2 * PAIRS), "test", "False", "False", "False",
                 ";".join(f"http://127.0.0.1:{port}/{p.name}" for p in paths),
                 ";".join(str(p.stat().st_size) for p in paths),
                 ";".join(hashlib.md5(p.read_bytes()).hexdigest() for p in paths)])
head = ["run_accession", "participant_code", "library_layout", "ena_read_count", "library_batch", "flag_repeat_sequencing",
        "flag_low_depth", "flag_very_deep", "fastq_ftp", "fastq_bytes", "fastq_md5"]
(work / "runs.tsv").write_text("\n".join("\t".join(r) for r in [head] + rows) + "\n")
(work / "accessions.txt").write_text("\n".join(TRUTH) + "\n")
(work / "truth.tsv").write_text("run\ttaxid\tpercent\n" + "".join(
    f"{run}\t{t or 0}\t{pct}\n" for run, shares in TRUTH.items() for t, pct in shares.items()))

db = work / "db"
(db / "taxonomy").mkdir(parents=True, exist_ok=True)
(db / "taxonomy" / "nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\t-\t|\n" for t, p, r, _ in TAXA))
(db / "taxonomy" / "names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in TAXA))
fasta = work / "genomes.fa"
fasta.write_text("".join(f">seq{t}|kraken:taxid|{t}\n{s}\n" for t, s in GENOMES.items()))
for args in (["--add-to-library", str(fasta), "--no-masking"], ["--build", "--threads", "2", "--no-masking"]):
    subprocess.run(["kraken2-build", *args, "--db", str(db)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
print("Synthetic reads and database written to", work)
