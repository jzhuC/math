#!/usr/bin/env bash
# Optional. Creates a fresh build/replay.XXXXXX directory on every invocation.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
mkdir -p build
dest=$(mktemp -d build/replay.XXXXXX)
echo "New results at $dest"
python3 -B artifact/src/generate.py --out "$dest/certificates"
python3 -BSO artifact/src/check_paper.py --certificates "$dest/certificates"
python3 -B experiments/threshold/discover.py --out "$dest/threshold"
python3 -BSO experiments/threshold/check.py --out "$dest/threshold" --export
python3 -B experiments/run.py --out "$dest/synthetic"
python3 -BSO experiments/audit.py --out "$dest/synthetic" --sqlite
python3 -BSO experiments/direct_count.py --out "$dest/synthetic"
python3 -BSO artifact/src/probes.py --csv > "$dest/probes.csv"
cmp "$dest/probes.csv" artifact/results/probes.csv
cmp "$dest/synthetic/instances.csv" experiments/results/instances.csv
if [[ "$#" -gt 0 ]]; then
    if [[ "$#" = 1 && "$1" = "--download" ]]; then
        python3 -B artifact/src/flights.py --download --out "$dest/flights" > "$dest/flights.log"
    elif [[ "$#" = 2 && "$1" = "--archive" ]]; then
        python3 -B artifact/src/flights.py --archive "$2" --out "$dest/flights" > "$dest/flights.log"
    else
        echo "Usage: bash rebuild.sh [--archive PATH | --download]" >&2
        exit 2
    fi
    cmp "$dest/flights/flights.csv" artifact/results/flights.csv
    echo "PASS flight answer counts and bounds reproduced"
fi
echo "PASS regenerated models and arithmetic at $dest"

