"""Build a Kraken2 database of gut microbes from complete genomes in ENA.

An alternative to the Standard-8 index for anyone who cannot download it.
Use one database or the other for the whole group: results from the two cannot be combined.

Usage: python scripts/00_build_gut_database.py DB_DIR [MAX_SIZE_GB] [FASTA_DIR]
  MAX_SIZE_GB  memory the finished database will need (default 5)
  FASTA_DIR    keeps the downloaded genomes (default DB_DIR/genomes)

Reads metadata/gut_reference_genomes.tsv (one to four genomes per species) and metadata/gut_taxonomy.tsv.
Needs kraken2 on the PATH, about 10 GB of disk, and time: allow an hour or two.
Safe to restart: genomes already downloaded are kept.
"""
import csv
import subprocess
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

db = Path(sys.argv[1])
max_gb = float(sys.argv[2]) if len(sys.argv) > 2 else 5
fasta = Path(sys.argv[3]) if len(sys.argv) > 3 else db / "genomes"
meta = Path(__file__).resolve().parent.parent / "metadata"
genomes = list(csv.DictReader(open(meta / "gut_reference_genomes.tsv"), delimiter="\t"))
taxa = list(csv.DictReader(open(meta / "gut_taxonomy.tsv"), delimiter="\t"))
fasta.mkdir(parents=True, exist_ok=True)


def fetch(g):
    """Download one genome, check its length, and label it with its species taxid."""
    out = fasta / f"{g['accession']}.fa"
    if out.exists():
        return None
    why = ""
    for attempt in range(6):
        try:
            url = f"https://www.ebi.ac.uk/ena/browser/api/fasta/{g['accession']}"
            header, seq = urllib.request.urlopen(url, timeout=180).read().split(b"\n", 1)
            n = len(seq.replace(b"\n", b""))
            if n == int(g["base_count"]):
                part = out.with_suffix(".part")
                part.write_bytes(f">{g['accession']}|kraken:taxid|{g['species']}\n".encode() + seq.rstrip() + b"\n")
                part.rename(out)
                return None
            why = f"{n} bases, expected {g['base_count']}"
        except (OSError, ValueError) as e:
            why = str(e)
        time.sleep(min(5 * 2 ** attempt, 60))
    return f"{g['accession']} ({g['sp_name']}): {why}"


with ThreadPoolExecutor(4) as pool:
    failed = [x for x in pool.map(fetch, genomes) if x]
if failed:
    sys.exit("Not downloaded, run again:\n  " + "\n  ".join(failed))
print(f"{len(genomes)} genomes ready")

(db / "taxonomy").mkdir(parents=True, exist_ok=True)
with open(db / "taxonomy/nodes.dmp", "w") as nodes, open(db / "taxonomy/names.dmp", "w") as names:
    for t in taxa:
        nodes.write(f"{t['tax_id']}\t|\t{t['parent']}\t|\t{t['rank']}\t|\t-\t|\n")
        names.write(f"{t['tax_id']}\t|\t{t['name']}\t|\t\t|\tscientific name\t|\n")

# one library file; kraken2-build masks low-complexity sequence as it is added
if not (db / "library_added").exists():
    joined = db / "library.fa"
    with open(joined, "wb") as f:
        for g in genomes:
            f.write((fasta / f"{g['accession']}.fa").read_bytes())
    subprocess.run(["kraken2-build", "--add-to-library", str(joined), "--db", str(db)], check=True)
    joined.unlink()
    (db / "library_added").touch()
subprocess.run(["kraken2-build", "--build", "--db", str(db), "--threads", "2", "--max-db-size", str(int(max_gb * 1e9))], check=True)
print("Database ready in", db)
