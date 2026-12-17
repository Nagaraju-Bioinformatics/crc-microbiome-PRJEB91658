#!/usr/bin/env bash
# Run the whole pipeline on synthetic reads with a known answer (about a minute).
# Run this first on a new computer: if it ends in PASS, the installation works.
# Usage: bash test/run_test.sh
set -euo pipefail
cd "$(dirname "$0")/.."
work=test/work
port=8765
rm -rf "$work"; mkdir -p "$work"

python test/make_test_data.py "$work" "$port"
cat > "$work/config.env" <<EOF
DB_NAME=synthetic_test_database
CONFIDENCE=0.1
MIN_HIT_GROUPS=3
MIN_QUALITY=20
MIN_LENGTH=50
THREADS=2
MEMORY_MAPPING=yes
KEEP_RAW=yes
ACCESSIONS=$work/accessions.txt
METADATA=$work/runs.tsv
DB_DIR=$work/db
OUT=$work/output
EOF

python -m http.server "$port" --bind 127.0.0.1 --directory "$work/served" > "$work/server.log" 2>&1 &
server=$!
trap 'kill $server 2>/dev/null || true' EXIT
sleep 2
bash scripts/run_pipeline.sh "$work/config.env"
python test/check_test.py "$work"
