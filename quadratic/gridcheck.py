"""Independent regular-collision certificates for the final grid family.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from math import gcd
from pathlib import Path
from subprocess import run
import csv
import sys

from hunt import TAILS, irreducible, verify

if not __debug__:
    raise SystemExit("Assertions are required")

DATA = Path(__file__).with_name("grid.csv")


def family():
    # U=2^u and e=U^k, with u,k odd. After ideal cancellation
    # E=q-U and Delta=-UT up to simultaneous sign.
    for u in range(3, 28, 2):
        for k in range(1, 28 // u + 1, 2):
            U, T = 1 << u, 1 << ((u*k-1)//2)
            q = (U**k-1)//(U-1)
            bound = ((q-U)**2 + 2*(T*U)**2 - 1)//2
            if bound < 10**15:
                yield (u, k), (U, T, q, bound)


def check(finder=None):
    cases = dict(family())
    product = dict.fromkeys(cases, 1)
    if finder is None:
        with DATA.open() as f:
            records = [tuple(map(int, row)) for row in csv.reader(f)]
        hits = {row[:3]: row[3:] for row in records}
        assert len(hits) == len(records)
    else:
        hits, records = {}, []
    for n, tail in {**TAILS, 43: 89}.items():
        p = {9: 3, 25: 5, 27: 3}.get(n, n)
        assert n in (p, p*p, p**3) and all(p % i for i in range(2, p))
        irreducible(n, tail)
        M, rho = (1 << n)-1, 1 << ((n+1)//2)
        jobs = {}
        for (u, k), (U, T, q, bound) in cases.items():
            if product[u, k] >= bound or product[u, k] % p == 0 or gcd(q, M) > 1:
                continue
            d = ((q-U+T*U*rho)*pow(q, -1, M)) % M or M
            jobs[n, u, k] = d
        if finder and jobs:
            batch = "".join(f"{n} {tail} {d}\n" for d in jobs.values())
            out = run([finder], input=batch, capture_output=True, text=True, check=True)
            replies = [tuple(map(int, r.split(","))) for r in out.stdout.splitlines()]
            assert len(replies) == len(jobs)
            for key, (degree, d, x, y) in zip(jobs, replies):
                assert degree == n and d == jobs[key]
                if x:
                    hits[key] = (d, x, y)
                    records.append(key + hits[key])
        for key, d in jobs.items():
            if key in hits:
                exponent, x, y = hits.pop(key)
                assert d == exponent
                verify(n, tail, d, x, y)
                product[key[1:]] *= p
    assert not hits
    print("Witness counts by dimension", sorted(Counter(r[0] for r in records).items()))
    for case, value in product.items():
        print(case, value, cases[case][-1], "pass" if value >= cases[case][-1] else "short")
    assert all(product[case] >= cases[case][-1] for case in cases)
    if finder:
        with DATA.open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(records)
    print(len(cases), "certified classes,", len(records), "witnesses")


if __name__ == "__main__":
    check(*sys.argv[1:])
