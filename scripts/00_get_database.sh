#!/usr/bin/env bash
# Download and unpack the shared Kraken2 database (once per computer).
# Usage: bash scripts/00_get_database.sh [config.env]
set -euo pipefail
cd "$(dirname "$0")/.."
source "${1:-config.env}"

mkdir -p "$DB_DIR"
if [ -s "$DB_DIR/hash.k2d" ]; then echo "Database already in $DB_DIR"; exit 0; fi
archive="$DB_DIR.tar.gz"
curl -fL -C - -o "$archive" "$DB_URL"
curl -fL -o "$DB_DIR/official.md5" "$DB_MD5_URL"

sum=$(python -c 'import hashlib,sys
h=hashlib.md5()
with open(sys.argv[1],"rb") as f:
    while c:=f.read(1<<20): h.update(c)
print(h.hexdigest())' "$archive")
echo "$sum  $(basename "$archive")" > "$DB_DIR/downloaded.md5"
if grep -q "$sum" "$DB_DIR/official.md5"; then
  echo "Archive checksum matches the published one"
else
  echo "WARNING: $sum is not in $DB_DIR/official.md5. Compare the two by eye before using this database."
fi
tar -xzf "$archive" -C "$DB_DIR"
for f in hash.k2d opts.k2d taxo.k2d; do
  [ -s "$DB_DIR/$f" ] || { echo "Missing $f after unpacking" >&2; exit 1; }
done
rm "$archive"
echo "Database ready in $DB_DIR"
