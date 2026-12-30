#!/usr/bin/env python3
"""Check the branch equations, a free-basis computation of signs, and identities.

Standard library only.  Does not import generate.py.
"""
from csv import DictReader
from functools import lru_cache
from itertools import combinations, product
from math import comb, gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required. Remove -O.")

ROOT = Path(__file__).resolve().parent
PARITY = str.maketrans("0123456789abcdef", "01" * 8)


def unpack(x):
    return int(format(x, "x")[-1::-4].translate(PARITY)[::-1], 2)


@lru_cache(4096)
def pack(x):
    assert 0 <= x and x.bit_length() < 65536
    return int("000".join(format(x, "b")), 16)


def mul(x, y, length):
    # Ordinary integer convolution, reserving sixteen bits per coefficient.
    mask = (1 << length) - 1
    return unpack(pack(x & mask) * pack(y & mask)) & mask


def power(x, d, length):
    t = 1
    for b in bin(d)[2:]:
        t = mul(t, t, length)
        if b == "1":
            t = mul(t, x, length)
    return t


def compose(x, y, length):
    # y has zero constant coefficient.
    assert not y & 1
    result = 0
    for b in bin(x)[2:]:
        result = mul(result, y, length) ^ int(b)
    return result


def divide(x, y, length):
    assert y & 1
    value = 0
    for i in range(length):
        if x & (1 << i):
            x ^= y << i
            value ^= 1 << i
    assert not x % (1 << length)
    return value


def traces(rho, n):
    # w^2 = K(R) + w*L(R), R=w^2*rho(w). Remove R^i and wR^i in order.
    assert rho & 1
    length = 2*n+2
    remainder = 4
    term = 1
    K = L = 0
    for i in range(n+1):
        if remainder >> (2*i) & 1:
            K ^= 1 << i
            remainder ^= term
        if remainder >> (2*i+1) & 1:
            L ^= 1 << i
            remainder ^= term << 1
        term = mul(term, rho << 2, length)
    assert remainder % (1 << length) == 0
    cube = power(L, 3, n+1) ^ mul(L, K, n+1)
    return K, L, cube


def read():
    data = {}
    expected = [("X" + str(i), 493) for i in range(1, 5)]
    expected.extend((("t_unit", 493), ("w_unit", 493), ("rho", 247),
                     ("L1", 124), ("L3", 124), ("poles", 7)))
    with (ROOT / "branch.csv").open(encoding="ascii", newline="") as fp:
        rows = DictReader(fp)
        assert rows.fieldnames == ["series", "bits", "hex"]
        for row in rows:
            k, n, h = row.values()
            assert expected.pop(0) == (k, int(n))
            data[k] = int(h, 16)
            assert data[k].bit_length() <= int(n)
    assert not expected
    return data


def branch():
    s = read()
    r = 493
    x = (1, s["X1"], s["X2"], s["X3"], s["X4"], 1)
    orders = (81, 108, 144, 192, 256, 324)
    for i in range(5):
        X, Y = x[i:i+2]
        a, b = orders[i:i+2]
        assert 0 < a < b and X & Y & 1
        h = power(1 ^ (X << a), 5, r+a)
        g = power(1 ^ (Y << b), 3, r+a)
        assert (h ^ g) & -(h ^ g) == 1 << a
        left = mul(power(X, 5, r), g, r)
        right = mul(power(Y, 3, r), (h ^ g) >> a, r)
        if i < 4:
            assert 4*a == 3*b and left == right
        else:
            assert 4*a == 3*b+52 and left == mul(s["t_unit"], right, r)
    w = s["w_unit"]
    assert mul(power(w, 81, r), 1 ^ (1 << 81), r) == 1
    # R^13=t after substituting w(z) directly.
    rho = compose(s["rho"], w << 2, r)
    assert power(mul(rho, power(w, 2, r), r), 13, r) == s["t_unit"]
    K, L, cube = traces(s["rho"], 123)
    assert (L, cube) == (s["L1"], s["L3"])
    assert L & -L == 1 << 41 and K & -K == 2
    H = divide(K >> 1, power(L >> 41, 2, 81), 81)
    orders = [81-j for j in range(81) if H >> j & 1 and (81-j) % 13 == 0]
    assert orders == [13] and s["poles"] == sum(1 << (j//13) for j in orders)
    print("Checked all ten records, including the single surviving pole at t^-1.")


def quadratic_models():
    # R^-s = w^(-2s) + w^(-s), then replace w by a unit change in z.
    # Odd-pole reduction of the transferred class is known in advance.
    total = 0
    for s in range(1, 32, 2):
        n = 3*(s+1)//2
        length = 2*n+2
        c = 1 ^ (1 << s)
        u = power(c, (-pow(s, -1, 2**length.bit_length())) % (2**length.bit_length()), length)
        assert mul(c, power(u, s, length), length) == 1
        for change in (1, 3, 5, 11, 19, 29):
            rho = mul(power(change, 2, length), compose(u, change << 1, length), length)
            K, L, _ = traces(rho, n)
            d = (s+1)//2
            assert L & -L == 1 << d
            H = divide(K >> 1, power(L >> d, 2, s), s)
            for m in range(1, 2*s+2, 2):
                reduced = 0
                for k in range(1, s//m+1):
                    if H >> (s-k*m) & 1:
                        reduced ^= 1 << (k//(k & -k))
                assert reduced == (1 << (s//m) if s % m == 0 else 0)
                total += 1
    print("Quadratic transfer checks", total)


def threshold():
    total = hits = 0
    for C in range(4, 129, 4):
        for D in range(3, C, 2):
            g = gcd(C, D)
            kappa = C & -C
            for u in range(2, 11):
                q = 1 << u
                if C != q*D:
                    e = abs(C-q*D)
                    assert (e+min(kappa, q)-1 <= 7) == (e == 4)
                for j in range(1, 13):
                    s = x = (D//g)**j
                    delta = 0
                    for _ in range(j):
                        z = x*C//D
                        assert z*D == x*C
                        delta += min(z, kappa*x)-x
                        x = z
                    if x >= q*s:
                        assert (C-D)*x+delta > 7*s
                    else:
                        e = abs(C*x-q*D*s)
                        diff = e+delta+min(kappa*x, q*s)-x
                        hit = q == 4 and abs(C**(j+1)-4*D**(j+1)) <= 4*D**j
                        assert hit == (diff <= 7*s)
                        if hit:
                            assert e % 8 == 4 and diff == e+3*s
                            hits += 1
                    total += 1
    print("Threshold checks", total, "cases meeting the local conditions", hits)


def moments():
    A, B, q, ell = 5, 3, 4, 5
    increasing = []
    signs = 0
    infinity = 0
    for j in range(ell):
        x, y = (A-1)**j, q*B**j
        if j and x < y and abs(B*y-(A-1)*x) <= 4*B**j:
            increasing.append((j, B*y-(A-1)*x))
        infinity += comb(ell-1, j)*max(0, A*x-B*y-min(x, y))
    assert increasing == [(3, 68), (4, -52)]
    assert infinity == 52
    ordered = q*((2*B)**ell-2*B**ell)+2*max(0, q*B**ell-A**ell)+infinity
    assert ordered == 29212
    for j in range(1, ell+1):
        if (A-1)**j > q*B**j:
            signs ^= comb(ell, j) & 1
    assert (A-1) < q*B and A % 4 == 1 and signs == 1
    print("Letter count", ordered//2, "sheet shift sign", signs)

def ordering():
    # For singleton and double orbits, compare unordered traces to
    # inversion counts for each power of Frobenius on the same set.
    total = 0
    for d, poly in enumerate((3, 7, 11, 19, 37, 67), 1):
        q = 1 << d
        table = [[0]*q for _ in range(q)]
        for x, y in product(range(q), repeat=2):
            r = x
            for b in bin(y)[2:][::-1]:
                if b == "1":
                    table[x][y] ^= r
                r <<= 1
                if r >= q:
                    r ^= poly
        inv = [0]+[row.index(1) for row in table[1:]]
        square = [table[x][x] for x in range(q)]
        seen, orbits = set(), []
        for x in range(q):
            if x in seen:
                continue
            orb = [x]
            while square[orb[-1]] != x:
                orb.append(square[orb[-1]])
            seen.update(orb)
            orbits.append(orb)
        cases = orbits+[a+b for a, b in combinations(orbits, 2)]
        for points in cases:
            x = sorted(points)
            pairs = list(combinations(range(len(x)), 2))
            P = 0
            for i, j in pairs:
                P ^= table[table[x[i]][x[j]]][square[inv[x[i]^x[j]]]]
            y = x
            for h in range(1, d+1):
                y = [square[z] for z in y]
                U = 0
                for i, j in pairs:
                    num = table[x[i]][y[j]] ^ table[y[i]][x[j]]
                    den = table[x[i]^x[j]][y[i]^y[j]]
                    U ^= table[num][inv[den]]
                assert U == (sum(y[i] > y[j] for i, j in pairs) & 1)
                assert h != 1 or U == P
                total += 1
    print("Ordering checks", total)


if __name__ == "__main__":
    branch()
    quadratic_models()
    threshold()
    moments()
    ordering()
