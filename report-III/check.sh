#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
(cd rank && python3 compressed.py && python3 audit.py && python3 audit23.py && python3 middle.py ranks.csv ranks23.csv && python3 fraction_bound.py)
(cd longruns && python3 verify.py)
(cd sparse && python3 verify.py)
(cd dense && python3 verify.py)
echo 'All certificate and table checks passed.'
