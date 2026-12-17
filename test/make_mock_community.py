"""Make a MOCK community: simulated Illumina reads from three real, finished genomes.

These are not study samples. The mixture is known, so the recovered genomes can be checked.
Needs art_illumina on the PATH.

Usage: python test/make_mock_community.py GENOME_DIR WORK_DIR PORT
GENOME_DIR holds Escherichia_coli.fa, Bacteroides_fragilis.fa and Haemophilus_influenzae.fa
"""
import gzip
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

genomes, work, port = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
# genome: (species taxid, genus taxid, read depth in MOCK0001, in MOCK0002)
MIX = {"Escherichia_coli": (562, 561, 25, 10),
       "Bacteroides_fragilis": (817, 816, 12, 30),
       "Haemophilus_influenzae": (727, 724, 40, 20)}

served = work / "served"
served.mkdir(parents=True)
rows, truth = [], []
for i, run in enumerate(("MOCK0001", "MOCK0002")):
    mates = {1: served / f"{run}_1.fastq.gz", 2: served / f"{run}_2.fastq.gz"}
    handles = {m: gzip.open(p, "wb", compresslevel=1) for m, p in mates.items()}
    pairs = 0
    for k, (name, (species, _, *depth)) in enumerate(MIX.items()):
        prefix = work / f"{run}_{name}_"
        subprocess.run(["art_illumina", "-ss", "HS25", "-p", "-l", "150", "-m", "350", "-s", "50", "-f", str(depth[i]), "-na", "-q",
                        "-rs", str(100 * i + k + 1), "-i", str(genomes / f"{name}.fa"), "-o", str(prefix)],
                       check=True, stdout=subprocess.DEVNULL)
        for m in (1, 2):
            fq = Path(f"{prefix}{m}.fq")
            if m == 1:
                n = sum(1 for _ in open(fq, "rb")) // 4
                pairs += n
                truth.append((run, name, species, depth[i], n))
            with open(fq, "rb") as f:
                shutil.copyfileobj(f, handles[m])
            fq.unlink()
    for h in handles.values():
        h.close()
    paths = list(mates.values())
    rows.append([run, f"M{i + 1}", "PAIRED", str(2 * pairs), "mock", "False", "False", "False",
                 ";".join(f"http://127.0.0.1:{port}/{p.name}" for p in paths),
                 ";".join(str(p.stat().st_size) for p in paths),
                 ";".join(hashlib.md5(p.read_bytes()).hexdigest() for p in paths)])
head = ["run_accession", "participant_code", "library_layout", "ena_read_count", "library_batch", "flag_repeat_sequencing",
        "flag_low_depth", "flag_very_deep", "fastq_ftp", "fastq_bytes", "fastq_md5"]
(work / "runs.tsv").write_text("\n".join("\t".join(r) for r in [head] + rows) + "\n")
(work / "accessions.txt").write_text("MOCK0001\nMOCK0002\n")
(work / "truth.tsv").write_text("run\tgenome\ttaxid\tdepth\tread_pairs\n" + "".join("\t".join(map(str, t)) + "\n" for t in truth))

# a small Kraken2 database holding only these three genomes
db = work / "db"
(db / "taxonomy").mkdir(parents=True)
taxa = [(1, 1, "no rank", "root"), (2, 1, "superkingdom", "Bacteria")]
with open(work / "library.fa", "w") as lib:
    for name, (species, genus, *_) in MIX.items():
        taxa += [(genus, 2, "genus", name.split("_")[0]), (species, genus, "species", name.replace("_", " "))]
        for line in open(genomes / f"{name}.fa"):
            lib.write(f">{line[1:].split()[0]}|kraken:taxid|{species}\n" if line.startswith(">") else line)
(db / "taxonomy/nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\t-\t|\n" for t, p, r, _ in taxa))
(db / "taxonomy/names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in taxa))
for args in (["--add-to-library", str(work / "library.fa"), "--no-masking"], ["--build", "--threads", "2", "--no-masking"]):
    subprocess.run(["kraken2-build", *args, "--db", str(db)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
print((work / "truth.tsv").read_text())
