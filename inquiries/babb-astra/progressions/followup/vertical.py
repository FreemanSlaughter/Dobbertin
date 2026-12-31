"""Check the vertical cuts by factorial moments and exact Cramer signs."""
from pathlib import Path
from math import gcd
import csv
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from newton.check import bounds, progression

if not __debug__:
    raise SystemExit("Enable assertions")


def main():
    with (ROOT / 'vertical.csv').open() as stream:
        rows = csv.reader(stream)
        assert next(rows) == ['n', 't', 'length', 's', 'bound', 'minors']
        for row in rows:
            n, t, ell, s, expected, _ = map(int, row)
            assert 1 < ell < n and 0 < s and gcd(n, 3*s*ell) == gcd(ell, s) == 1
            assert s == min(ell*t % n, -ell*t % n)
            v = bounds(progression(ell, s), vertical=True)
            print(n, t, ell, s, v, flush=True)
            assert v == expected and v**2 < 1 << n


if __name__ == "__main__":
    main()
