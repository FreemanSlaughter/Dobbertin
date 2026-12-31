"""Signed blocks. Exact analytic thresholds, independent field checks and local identities."""

import csv
from fractions import Fraction as F
from itertools import product
from math import comb, gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

HERE = Path(__file__).resolve().parent


def star(a):
    return max(a, -3 * a)


# Evaluate the coefficient at a rational specialization, using a direct
# expansion for the three denominator factors and the six numerator factors.
def bound3(u, a, b, x):
    D = star(a) + star(b) * x**u - 1
    w = (1, x, x * x)
    complete = [
        sum(w[1] ** j * w[2] ** k for j in range(s + 1) for k in range(s + 1 - j))
        for s in range(4)
    ]
    coeff = 0
    for i, j, k in product(range(3), repeat=3):
        s = 3 - i - j - k
        if s < 0:
            continue
        coeff += (
            comb(2, i)
            * comb(2, j)
            * comb(2, k)
            * 2 ** (i + j + k)
            * x ** (j + 2 * k)
            * D**s
            * complete[s]
        )
    return F(1, 2) * D**3 * coeff


def thresholds():
    values = [-5, -3, -1, 3, 5]
    pairs = {
        (a, b)
        for a, b in product(values, repeat=2)
        if (max(a, b) < 0 or (a * b < 0 and min(abs(a), abs(b)) >= 3))
        and star(a) + star(b) <= 18
    }
    assert len(pairs) == 12
    examples = [
        tuple(map(int, line.split()))
        for line in (HERE / "examples.txt").read_text().splitlines()
    ]
    expected = {(u, a, b) for a, b in pairs for u in (1, 2)}
    assert len(examples) == 24 and {row[:3] for row in examples} == expected
    low = F(1)
    high = F(2)
    for _ in range(48):
        x = (low + high) / 2
        if x**3 < 2:
            low = x
        else:
            high = x
    assert low**3 < 2 < high**3
    grid = {}
    for u, a, b, N in examples:
        # All numerator coefficients are nonnegative. The denominator
        # at the actual cubic root is the fixed integer 2.
        L = bound3(u, a, b, low)
        U = bound3(u, a, b, high)
        assert 2 ** (N - 1) <= L * L < U * U < 2**N
        assert U < (8 * (star(a) + star(b)) ** 2) ** 3 * 2 ** (2 * u)
        for n in range(3, N):
            if n % 3:
                grid[u, a, b, n] = (u * pow(3, -1, n)) % n
    print("Proved 24 exact order-three cutoffs.", len(grid), "finite cases")
    return examples, grid


def rem(a, f):
    while a.bit_length() >= f.bit_length():
        a ^= f << (a.bit_length() - f.bit_length())
    return a


def mul(x, y, f):
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
    return rem(z, f)


def power(x, d, f):
    z = 1
    for bit in bin(d)[2:]:
        z = mul(z, z, f)
        if bit == "1":
            z = mul(z, x, f)
    return z


def is_field(m, tail):
    f = (1 << m) | tail
    if not (0 < tail < (1 << m) and tail % 2):
        return False
    x = 2
    for i in range(1, m + 1):
        x = mul(x, x, f)
        if i < m and m % i == 0:
            a, b = x ^ 2, f
            while b:
                a, b = b, rem(a, b)
            if a != 1:
                return False
    return x == 2


def derivative(x, d, f):
    return power(x, d, f) ^ power(x ^ 1, d, f)


def certificates(examples, grid):
    fields = {}
    bad = set()
    local = 0
    with (HERE / "witnesses.csv").open() as src:
        rows = csv.reader(src)
        assert next(rows) == ["u", "a", "b", "n", "t", "m", "tail", "x", "y"]
        for row in rows:
            u, a, b, n, t, m, tail, x, y = map(int, row)
            key = (u, a, b, n)
            assert key not in bad and grid[key] == t and 2 <= m <= n and n % m == 0
            if m not in fields:
                assert is_field(m, tail)
                fields[m] = (1 << m) + tail
            f = fields[m]
            assert f == 2**m + tail
            assert 0 <= x < 1 << m and 0 <= y < 1 << m and (x ^ y) > 1
            d = 1 + (a + (b << t) - 1) % ((1 << m) - 1)
            assert derivative(x, d, f) == derivative(y, d, f), key
            local += int(m < n)
            bad.add(key)
    good = set(grid) - bad
    for u, a, b, n in sorted(good):
        assert n <= 19
        t = grid[u, a, b, n]
        d = 1 + (a + (b << t) - 1) % ((1 << n) - 1)
        if n not in fields:
            s = next(c for c in range(1, 2**n, 2) if is_field(n, c))
            fields[n] = 2**n + s
        outputs = set()
        for x in range(0, 1 << n, 2):
            value = derivative(x, d, fields[n])
            assert value not in outputs, (u, a, b, n)
            outputs.add(value)
        assert len(outputs) == 2 ** (n - 1)
    assert (len(bad), len(good), local) == (796, 46, 416)
    printed = (
        (HERE / "blocks.tex")
        .read_text()
        .split(r"\label{finite}", 1)[1]
        .split(r"\midrule", 1)[1]
        .split(r"\bottomrule", 1)[0]
    )
    printed_rows = []
    for row in printed.splitlines():
        if not row.strip():
            continue
        fields_tex = row.strip().rstrip("\\").split("&")
        a, b = map(int, fields_tex[:2])
        for u in (1, 2):
            N = int(fields_tex[2 * u])
            degrees = list(map(int, fields_tex[2 * u + 1].split(",")))
            assert degrees == sorted(n for j, c, d, n in good if (u, a, b) == (j, c, d))
            printed_rows.append((u, a, b, N))
    assert sorted(printed_rows) == sorted(examples)
    print(len(bad), "collisions, including", local, "in proper subfields")
    print(len(good), "APN instances by full enumeration")
    for u, a, b, N in examples:
        print((u, a, b), N, sorted(n for j, c, d, n in good if (u, a, b) == (j, c, d)))
    return good


def v2fac(e):
    return abs(e) & -abs(e)


def degree_checks():
    cases = 0
    for a, b in product(range(-127, 128, 2), repeat=2):
        if not (max(a, b) < 0 or (a * b < 0 and min(abs(a), abs(b)) >= 3)):
            continue
        A, B = abs(a), abs(b)
        E = v2fac(a - 1)
        r = gcd(a - 1, b)
        P, R = abs(a - 1) // E // r, B // r
        assert gcd(R, E * P) == 1 and P % 2
        if r > 1:
            assert (1 + (a * b > 0)) * r * P * R > max(P, R)
        if a * b > 0:
            assert 2 * (min(A, B) + 1) * max(A, B) > 4 * min(A, B) - 2
        else:
            pos = max(a, b)
            neg = -min(a, b)
            assert abs(a - 1) * B > min(abs(a - 1), E * B) or r > 1
            if neg >= 5:
                assert (pos - 1) * (neg - 1) > 2 * pos - 2
            elif pos >= 5:
                assert 4 * (pos - 1) > 10
            else:
                assert pos == neg == 3
            if (1 - a) * b > 0 and abs(1 - a) > B:
                if b > 0:
                    assert a + b <= 0 and F(a, 1 - b) >= 1
                else:
                    assert F(a, 1 - b) >= 1
        cases += 1
    print("Signed degree and ratio checks", cases)


def local_checks():
    f = (1 << 13) + 27
    assert is_field(13, 27)

    def exp(z, d):
        assert z
        return power(z, d % 8191, f)

    def prod(*terms):
        z = 1
        for t in terms:
            z = mul(z, t, f)
        return z

    def convert(X):
        return prod(X, exp(X ^ 1, -1))

    def binomial_mod2(a, j):
        return (comb(a, j) if a >= 0 else comb(j - a - 1, j)) % 2

    count = 0
    for a, b in product(range(-31, 32, 2), repeat=2):
        if a > 0 and b > 0 or (a * b < 0 and min(abs(a), abs(b)) == 1):
            continue
        z, w = convert(exp(2, b)), convert(exp(2, 1 - a))
        E = v2fac(a - 1)
        M = prod(exp(z, a - 1), exp(w, b))
        assert M == prod(exp(z ^ 1, a - 1), exp(w ^ 1, b))

        def coeff(j, z=z, w=w, a=a, b=b):
            if not binomial_mod2(a, j):
                return 0
            return prod(exp(z, a - j), exp(w, b)) ^ prod(
                exp(z ^ 1, a - j), exp(w ^ 1, b)
            )

        assert all(coeff(j) == 0 for j in range(1, E))
        assert coeff(E) == prod(M, exp(z, E) ^ z, exp(prod(z, z ^ 1), -E)) != 0
        assert coeff(E + 1) != 0
        count += 1
    print("Signed expansions in the field of order 8192", count)


def lattice_checks():
    # The dimensions lie in the truncated and untruncated regimes.
    cases = 0
    for n in range(81, 401):
        if gcd(n, 210) > 1:
            continue
        for t in range(n):
            best = []
            for h in range(1, 9):
                q = h * t // n
                for j in (q, q + 1):
                    if gcd(h, j) != 1:
                        continue
                    v = abs(h * t - j * n)
                    assert gcd(v, h) == 1
                    best.append((F(n - 4 * v, h), h, j, v))
            A, h, j, v = max(best)
            assert A >= F(n, 8) and v < F(n, 4)
            if h == 1:
                assert v in (t, n - t)
            else:
                assert v > 0
            cases += 1
    print("Moving-position checks", cases)


if __name__ == "__main__":
    degree_checks()
    local_checks()
    lattice_checks()
    certificates(*thresholds())
