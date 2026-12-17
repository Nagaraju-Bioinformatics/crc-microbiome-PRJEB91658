"""Stage 3: download one run's paired FASTQ files from ENA and verify their MD5 sums.

Usage: python scripts/02_download.py RUN MY_RUNS_TSV RAW_DIR
Interrupted downloads resume, for as long as each attempt gets further.
A file whose checksum is wrong is deleted and fetched again.
"""
import fcntl
import hashlib
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

run, runs_file, raw_dir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
raw_dir.mkdir(parents=True, exist_ok=True)
row = pd.read_csv(runs_file, sep="\t", dtype=str).set_index("run_accession").loc[run]


# Only one process may fetch a run at a time; a second one waits here and then finds the files ready
lock = open(raw_dir / f".{run}.lock", "w")
fcntl.flock(lock, fcntl.LOCK_EX)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def fetch(url, part, size):
    have = part.stat().st_size if part.exists() else 0
    if have >= size:
        return
    req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
    with urllib.request.urlopen(req, timeout=60) as r:
        mode = "ab" if have and r.status == 206 else "wb"   # 200 = server restarted the file
        with open(part, mode) as f:
            while chunk := r.read(1 << 20):
                f.write(chunk)


files = zip(row.fastq_ftp.split(";"), row.fastq_bytes.split(";"), row.fastq_md5.split(";"))
for mate, (address, size, expected) in enumerate(files, start=1):
    url = address if "://" in address else "https://" + address
    final = raw_dir / f"{run}_{mate}.fastq.gz"
    if final.exists() and md5(final) == expected:
        print(f"{final.name}: already here, checksum ok")
        continue
    part = final.with_suffix(".part")
    stuck = 0                                     # attempts in a row that fetched nothing new
    while stuck < 5:
        before = part.stat().st_size if part.exists() else 0
        try:
            fetch(url, part, int(size))
            if part.stat().st_size >= int(size):
                if md5(part) == expected:
                    part.rename(final)
                    print(f"{final.name}: downloaded, checksum ok")
                    break
                print(f"{final.name}: checksum wrong, starting this file again")
                part.unlink()
                stuck += 1
                continue
        except OSError as e:
            print(f"{final.name}: connection lost ({e})")
        have = part.stat().st_size if part.exists() else 0
        stuck = 0 if have > before else stuck + 1
        print(f"{final.name}: {have / int(size):.0%} downloaded, resuming")
        time.sleep(min(5 * 2 ** stuck, 60))
    else:
        sys.exit(f"{final.name}: five attempts in a row failed. Run the same command later; it will resume.")
