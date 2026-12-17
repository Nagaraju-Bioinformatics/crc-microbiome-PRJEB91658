"""Rough estimate of how much human DNA each run holds, without a human genome database.

Usage: python scripts/06_human_check.py OUT_DIR
Writes OUT_DIR/tables/human_dna_check.csv

Counts a 25-base piece of the Alu repeat, which is very common in human DNA and absent from bacteria,
in the first 40 MB of each run's read 1 file on ENA (about 0.6 million reads). In GRCh38 chromosomes
1, 8 and 20 the piece occurs 38,616 times in 439.2 million bases, so about 1.108% of purely human
150-base reads would contain it. The share of reads with it, divided by 1.108%, estimates the human share.
A rough figure: a few reads more or less change small values. It cannot see human reads removed before upload.
"""
import sys
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

out = Path(sys.argv[1])
ALU = (b"CCTGTAATCCCAGCACTTTGGGAGG", b"CCTCCCAAAGTGCTGGGATTACAGG")      # both strands
EXPECTED, BYTES = 0.01108, 40_000_000
runs = pd.read_csv(out / "tables/my_runs.tsv", sep="\t", dtype=str)


def check(r):
    url = r.fastq_ftp.split(";")[0]
    url = url if "://" in url else "https://" + url
    for i in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Range": f"bytes=0-{BYTES - 1}"}), timeout=90) as page:
                data = page.read(BYTES)
            if len(data) >= 0.98 * BYTES:
                break
        except OSError:
            pass
        time.sleep(5)
    else:
        return dict(run_accession=r.run_accession)
    reads = zlib.decompressobj(31).decompress(data).split(b"\n")[1::4][:-1]
    found = sum(any(a in read for a in ALU) for read in reads)
    return dict(run_accession=r.run_accession, ena_sample_type=r.ena_sample_type, reads_checked=len(reads), reads_with_alu=found,
                human_estimate_percent=round(100 * found / len(reads) / EXPECTED, 3))


with ThreadPoolExecutor(4) as pool:
    table = pd.DataFrame(pool.map(check, runs.itertuples()))
table.to_csv(out / "tables/human_dna_check.csv", index=False)
print(table.to_string(index=False))
