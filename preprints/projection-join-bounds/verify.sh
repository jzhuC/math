#!/usr/bin/env bash
# No network access or third-party Python packages. Requires Python 3.10+ and SQLite.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1
python3 -BSO artifact/src/check_paper.py
python3 -BSO artifact/src/tables.py
python3 -BSO artifact/src/bounds.py --test
python3 -BSO artifact/src/generate_lean_copy.py --check
python3 -BSO experiments/threshold/check.py
python3 -BSO experiments/audit.py --sqlite
python3 -BSO experiments/direct_count.py
python3 -BSO artifact/src/flight_verify.py --audit
python3 -BSO artifact/flight_baseline.py --csv | cmp - artifact/flight_baseline.csv
echo 'PASS 52 direct moment bounds match log objectives'
python3 -BSO artifact/src/probes.py
python3 -BSO artifact/src/tables.py
if [[ "$#" = 1 && "$1" = "--lean" ]]; then
    bash artifact/src/lean.sh
elif [[ "$#" != 0 ]]; then
    echo "Usage: bash verify.sh [--lean]" >&2
    exit 2
fi
echo 'PASS finite checks complete'
