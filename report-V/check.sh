#!/usr/bin/env bash
set -eu
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'if not __debug__: raise SystemExit("Enable Python assertions")'
(cd certificates && python3 cover.py && python3 rank_bound.py && python3 verify.py)
(cd composite && python3 verify.py)
(cd even && python3 verify.py)
