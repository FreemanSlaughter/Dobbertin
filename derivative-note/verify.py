"""Finite checks for the even-degree derivative note, using Python 3.10+."""
from collections import Counter
import csv
from functools import lru_cache
from math import gcd
from pathlib import Path
import sys

import cycles as poly


def rank(columns):
    basis = {}
    for v in columns:
        while v:
            i = v.bit_length()
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
    return len(basis)


@lru_cache(maxsize=None)
def singleton(ell):
    """Count classes with exactly one critical point, by binary linear algebra."""
    if ell == 1:
        return 0
    assert ell % 2
    a = ell // 2
    f = poly.G(a)
    assert poly.degree(f) == a
    # The algebra is F_2[Y]/(G_ell). Generate F_2[Y**ell].
    y_to_ell = poly.rem(1 << ell, f)
    v = 1
    columns = []
    for _ in range(a):
        columns.append(v)
        v = poly.rem(poly.mul(v, y_to_ell), f)
        if v == 1:
            break
    multiplied = [poly.rem(v << 1, f) for v in columns]
    return 2*rank(columns) - rank(columns + multiplied)


def kind(m):
    s = 2 * (m & -m)
    ell = 2*m // s
    assert ell % 2 and s >= 4
    if ell == 1:
        return 'Gold'
    if ell == s - 1:
        return 'Kasami'
    previous = s*s - s + 1
    while previous < 2*m+1:
        previous = s*s*previous - s + 1
    if previous == 2*m+1:
        return 'decomposable'
    if singleton(ell):
        return 'single'
    if singleton(gcd(ell, s-1)):
        return 'tame'
    return 'certificate'


def certificates(build=False):
    kinds = {m:kind(m) for m in range(2,2048,2)}
    counts = Counter(kinds.values())
    print('Even m below 2048:', len(kinds), sorted(counts.items()), flush=True)
    needed = [m for m in kinds if kinds[m] == 'certificate']
    path = Path(__file__).with_name('certificates.csv')
    if build:
        with path.open('w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['m','P','prime','lengths'])
            for m in needed:
                for p in range(2,1024):
                    if poly.irreducible(p) and (row := poly.candidate(m,p)):
                        w.writerow(row)
                        print(m,p,row[2],flush=True)
                        f.flush()
                        break
                else:
                    raise RuntimeError(f'No certificate for m={m}')
    else:
        with path.open() as f:
            rows = list(csv.DictReader(f))
        assert [int(r['m']) for r in rows] == needed
        for r in rows:
            result = poly.candidate(int(r['m']),int(r['P']))
            assert result is not None
            assert list(map(str,result)) == list(r.values())
        print('Recomputed all',len(rows),'prime-cycle certificates.')


def reverse(f, width):
    return int(f'{f:0{width}b}'[::-1], 2)


def leading_root(f, a, b):
    # Extract the unique normalized inner polynomial of degree b if one exists.
    truncated = reverse(f >> (a*b + 1 - b), b)
    mask = (1 << b) - 1
    exponent = pow(a, -1, 1 << (b - 1).bit_length())
    root = 1
    while exponent:
        if exponent & 1:
            root = poly.mul(root, truncated) & mask
        truncated = poly.mul(truncated, truncated) & mask
        exponent >>= 1
    return reverse(root, b + 1)


def digits(f, base):
    # Each remainder must be constant for f to be a polynomial in base.
    outer = 0
    i = 0
    while f:
        r = poly.rem(f, base)
        if r > 1:
            return None
        f = poly.quotient(f ^ r, base)
        outer |= r << i
        i += 1
    return outer


def check_splits():
    hits = []
    count = 0
    for m in range(2, 2048, 2):
        if m & (m - 1) == 0:
            continue
        g = poly.G(m)
        for a in range(3, m//2 + 1, 2):
            if m % a:
                continue
            count += 1
            v = leading_root(g, a, m//a)
            u = digits(g, v)
            if u is not None:
                assert poly.compose(u, v) == g
                hits.append((2*m + 1, poly.degree(u), poly.degree(v)))
    assert hits == [(205,17,6), (3277,273,6), (3641,65,28)]
    print('Odd outer degree splits:', count, 'decompositions (d, outer, inner):', hits)


def frobenius(f, q):
    value = 0
    while f:
        i = (f & -f).bit_length() - 1
        value |= 1 << (i*q)
        f &= f-1
    return value


def direct_derivative(d):
    # Enumerate proper bit subsets of d, independently of the G recurrence.
    v = 0
    j = d
    while j:
        j = (j-1) & d
        v ^= 1 << j
    return v


def check_sequence():
    hits = []
    for s in (4,8,16):
        d = s*s - s + 1
        b = direct_derivative(d) ^ 1
        r, a = 3, 1
        while (d := s*s*d - s + 1) <= 250000:
            a = frobenius(r,s) ^ (frobenius(a,s*s) << (s-1))
            r = (frobenius(a,s) << 1) ^ frobenius(r,s*s)
            # Compose by binary powering using sparse polynomials.
            z = 0
            for i in range(poly.degree(r)+1):
                if (r >> i) & 1:
                    p = 1
                    for j in range(i.bit_length()):
                        if (i >> j) & 1:
                            p = poly.mul(p,frobenius(b,1 << j))
                    z ^= p
            assert z == direct_derivative(d)
            assert (d-1) == poly.degree(b)*poly.degree(r)
            hits.append(d)
    print('Exact identities in X for d =', sorted(hits))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run this verifier with assertions enabled.')
    check_sequence()
    check_splits()
    certificates(build=sys.argv[1:]==['build'])
