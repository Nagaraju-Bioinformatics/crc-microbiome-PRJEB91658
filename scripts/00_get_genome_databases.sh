#!/usr/bin/env bash
# Download reference data for the genome stages, using each tool's own downloader.
# Usage: bash scripts/00_get_genome_databases.sh config.env defense|checkm2|gtdbtk
#   defense   DefenseFinder and CRISPR-Cas models (small)
#   checkm2   CheckM2 protein database (about 3 GB)
#   gtdbtk    GTDB-Tk reference data (about 100 GB; server only)
set -euo pipefail
cd "$(dirname "$0")/.."
source "${1:-config.env}"
[ -n "${ENV_ROOT:-}" ] || ENV_ROOT="$(conda info --base)/envs"
tool() { local e="$ENV_ROOT/$1/bin"; shift; env PATH="$e:$PATH" "$@"; }

case "${2:-}" in
  defense)
    mkdir -p "$DEFENSE_MODELS"
    tool crc-defense defense-finder update --models-dir "$DEFENSE_MODELS" ;;
  checkm2)
    mkdir -p database/checkm2
    tool crc-checkm2 checkm2 database --download --path database/checkm2
    echo "Put this in config.env:"; echo "CHECKM2_DB=$(find database/checkm2 -name '*.dmnd' | head -1)" ;;
  gtdbtk)
    tool crc-gtdbtk download-db.sh -d "$PWD/database/gtdbtk"
    echo "Put this in config.env:"; echo "GTDBTK_DATA=$PWD/database/gtdbtk" ;;
  *) echo "Choose defense, checkm2 or gtdbtk" >&2; exit 1 ;;
esac
