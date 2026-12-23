#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
(cd units && python3 audit.py)
(cd search && python3 audit.py && cmp nonunits.csv independent.csv)
(cd hard && python3 verify.py && python3 check_golden.py)
python3 critical.py
python3 fullgroup.py
python3 indecomp.py
python3 cycles.py
python3 even.py
python3 verify205.py
(cd bounded && python3 verify.py)
python3 check_tables.py
(cd longruns && python3 verify.py)
echo "All certificate and table audits passed."
