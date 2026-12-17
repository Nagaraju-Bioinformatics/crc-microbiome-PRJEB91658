"""Give bins GTDB names by genome comparison, without running GTDB-Tk.

Usage: python scripts/04b_gtdb_by_ani.py OUT_DIR [REPRESENTATIVES.tsv] [GENOME_FOLDER]
Writes OUT_DIR/tables/gtdb_by_ani.csv

GTDB-Tk first compares each genome with GTDB's representative genome for every species, using skani.
A genome gets the species if identity is inside that species' limit (usually 95%) and the aligned
fraction is at least 0.5. This script does the same comparison, but ONLY against the representatives
listed in metadata/gtdb_representatives.tsv. A bin with no match is left without a name. That means
"not in the list", not "new species". Look up other species at https://gtdb.ecogenomic.org and add them.

Differences from GTDB-Tk: it uses the larger of the two aligned fractions, this script uses the bin's
own fraction, which is stricter. It uses each species' own identity limit, this script uses 95%.
It also places genomes without a match in a reference tree, which is not done here.
Genomes are downloaded from NCBI on first use. skani must be on the PATH.
"""
import gzip
import io
import re
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

out = Path(sys.argv[1])
listing = Path(sys.argv[2] if len(sys.argv) > 2 else "metadata/gtdb_representatives.tsv")
folder = Path(sys.argv[3] if len(sys.argv) > 3 else "database/gtdb_representatives")
MIN_ANI, MIN_ALIGNED = 95, 50


def get(url, tries=4):
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=90).read()
        except OSError:
            if i == tries - 1:
                raise
            time.sleep(3 * (i + 1))


def download(accession):
    path = folder / f"{accession}.fa"
    if path.exists():
        return path
    digits = accession.split("_")[1].split(".")[0]
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{accession[:3]}/{digits[:3]}/{digits[3:6]}/{digits[6:9]}/"
    name = next(n for n in re.findall(r'href="([^"/]+)/"', get(base).decode()) if n.startswith(accession + "_"))
    path.write_bytes(gzip.decompress(get(f"{base}{name}/{name}_genomic.fna.gz")))
    return path


reps = pd.read_csv(listing, sep="\t").set_index("accession")
folder.mkdir(parents=True, exist_ok=True)
files = [str(download(a)) for a in reps.index]
mags = pd.read_csv(out / "tables/mag_summary.csv")
rows = []
for m in mags.itertuples():
    fasta = out / "genomes" / m.run_accession / "bins" / f"{m.mag}.fa"
    text = subprocess.run(["skani", "dist", "--min-af", "5", "-q", str(fasta), "-r", *files], check=True, capture_output=True, text=True).stdout
    hits = pd.read_csv(io.StringIO(text), sep="\t")
    row = dict(run_accession=m.run_accession, mag=m.mag, size_bp=m.size_bp)
    ok = hits[(hits.ANI >= MIN_ANI) & (hits.Align_fraction_query >= MIN_ALIGNED)].sort_values("ANI", ascending=False)
    if len(ok):
        best = ok.iloc[0]
        acc = Path(best.Ref_file).stem
        row.update(gtdb_taxonomy=reps.gtdb_taxonomy[acc], gtdb_species=reps.gtdb_taxonomy[acc].split("s__")[1], ncbi_name=reps.ncbi_name[acc],
                   gtdb_release=reps.gtdb_release[acc], representative=acc, ani_percent=best.ANI,
                   bin_aligned_percent=best.Align_fraction_query, representative_aligned_percent=best.Align_fraction_ref)
    mixed = getattr(m, "looks_mixed", None) is True
    row["status"] = ("main species, but the bin is mixed" if mixed else "species match") if len(ok) else ("no name: the bin is mixed" if mixed else "no match in the list")
    rows.append(row)
table = pd.DataFrame(rows)
table["method"] = "skani against listed GTDB representatives (not GTDB-Tk)"
table.to_csv(out / "tables/gtdb_by_ani.csv", index=False)
print(table[[c for c in ("mag", "gtdb_species", "ani_percent", "bin_aligned_percent", "status") if c in table]].to_string(index=False))
