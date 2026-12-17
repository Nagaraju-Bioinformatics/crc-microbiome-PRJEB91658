"""Optional: fetch the next runs in the background while run_pipeline.sh works on the current one.

Usage: python scripts/02b_prefetch.py OUT_DIR [CONNECTIONS] [MAX_GB_WAITING]
Start it in a second terminal after run_pipeline.sh has started. Useful when ENA is slow.
It stops starting new downloads while more than MAX_GB_WAITING of raw reads are on disk.
"""
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Lock

import pandas as pd

out = Path(sys.argv[1])
connections = int(sys.argv[2]) if len(sys.argv) > 2 else 4
limit = float(sys.argv[3]) if len(sys.argv) > 3 else 6
runs = pd.read_csv(out / "tables/my_runs.tsv", sep="\t", dtype=str)
size = {r.run_accession: sum(int(b) for b in r.fastq_bytes.split(";")) / 1e9 for r in runs.itertuples()}
gate, started = Lock(), set()


def finished(run):
    return (out / "done" / run).exists()


def fetch(run):
    with gate:                                    # wait for room, one run at a time
        while sum(size[r] for r in started if not finished(r)) + size[run] > limit:
            time.sleep(10)
        started.add(run)
    if not finished(run):
        r = subprocess.run([sys.executable, "scripts/02_download.py", run, str(out / "tables/my_runs.tsv"), str(out / "raw")], capture_output=True, text=True)
        print(time.strftime("%H:%M:%S"), run, "ready" if r.returncode == 0 else "failed: " + r.stdout[-200:] + r.stderr[-200:], flush=True)


skip = set(sys.argv[4].split(",")) if len(sys.argv) > 4 else set()
todo = [r for r in runs.run_accession if not finished(r) and r not in skip]
with ThreadPoolExecutor(connections) as pool:
    list(pool.map(fetch, todo))
