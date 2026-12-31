"""Recompute all primitive minimizing relations for the 39-pair input."""
import csv
import hashlib
import io
from collections import Counter
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Enable assertions.")

ROOT = Path(__file__).resolve().parent
DIGEST = "e065fb74fc7a50c9491012c57f4dd8a906d043844db2861bc6d0e0cf0f5e4bf6"


def best(n,t):
    # Any residue beyond n/2, or length at least n, costs more than 17.
    choices = []
    for ell in range(1,n):
        s = min(ell*t%n, -ell*t%n)
        if gcd(ell,n) == gcd(ell,s) == 1 and s:
            choices.append((max(3*s,ell+2*s)-2,ell,s))
    bound = min(choices)[0]
    return sorted(row for row in choices if row[0] == bound)


def verify(write=False):
    path = ROOT/'input.csv'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST
    with path.open() as f:
        pairs = [(int(r['n']),int(r['t'])) for r in csv.DictReader(f)]
    assert pairs == sorted(set(pairs)) and len(pairs)==39
    histogram = Counter()
    buf = io.StringIO()
    out = csv.writer(buf,lineterminator='\n')
    out.writerow(['n','t','bound','ell','s'])
    for n,t in pairs:
        rows = best(n,t)
        histogram[rows[0][0]] += 1
        for bound,ell,s in rows:
            assert 13<=bound<=17 and (ell*t)%n in (s,n-s)
            out.writerow([n,t,bound,ell,s])
    target = ROOT/'relations.csv'
    if write:
        target.write_bytes(buf.getvalue().encode('ascii'))
    assert target.read_bytes()==buf.getvalue().encode('ascii')
    print("Minimum skew degree bounds:",sorted(histogram.items()))


if __name__ == '__main__':
    verify(sys.argv[1:]==['--write'])
