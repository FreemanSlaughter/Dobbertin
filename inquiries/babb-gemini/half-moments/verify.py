"""Independent checks for derivative moments of 1 + m*2^((n+1)/2)."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache, reduce
from math import comb, gcd, prod
from operator import xor
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

HERE = Path(__file__).resolve().parent


def binary_rem(x, p):
    while x.bit_length() >= p.bit_length():
        x ^= p << (x.bit_length() - p.bit_length())
    return x


def irreducible(f):
    n = f.bit_length() - 1
    x = 2
    for i in range(1, n + 1):
        x = binary_rem(sum(1 << (2 * k) for k in range(n) if x >> k & 1), f)
        if i < n and not n % i:
            a, b = f, x ^ 2
            while b:
                a, b = b, binary_rem(a, b)
            if a != 1:
                return False
    return x == 2


class Field:
    def __init__(self, n):
        self.n = n
        self.q = 1 << n
        self.f = next(f for f in range(self.q + 1, 2 * self.q, 2) if irreducible(f))
        assert self.f.bit_length() == n + 1

    def mul(self, a, b):
        if not a or not b:
            return 0
        if a == 1:
            return b
        if b == 1:
            return a
        result = 0
        while a:
            if a & 1:
                result ^= b
            a >>= 1
            b <<= 1
        return binary_rem(result, self.f)

    def power(self, x, n):
        result = 1
        for bit in bin(n)[2:]:
            result = self.mul(result, result)
            if bit == "1":
                result = self.mul(result, x)
        return result

    def inv(self, x):
        assert x
        return self.power(x, self.q - 2)

    def primitive_mth(self, m):
        assert (self.q - 1) % m == 0
        for u in range(2, self.q):
            r = self.power(u, (self.q - 1) // m)
            if all(self.power(r, h) != 1 for h in range(1, m) if m % h == 0):
                assert self.power(r, m) == 1
                return r
        raise AssertionError("no element of prescribed order")

    @staticmethod
    def trim(p):
        while p and not p[-1]:
            p.pop()
        return p

    def add(self, a, b):
        x = [0] * max(len(a), len(b))
        for f in (a, b):
            for j, c in enumerate(f):
                x[j] ^= c
        return self.trim(x)

    def product(self, a, b):
        r = [0] * (len(a) + len(b))
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    r[i + j] ^= self.mul(x, y)
        return self.trim(r)

    def divide(self, u, v):
        assert v
        inverse = self.inv(v[-1])
        r = list(u)
        q = [0] * max(0, len(u) - len(v) + 1)
        while len(r) >= len(v):
            k = len(r) - len(v)
            c = self.mul(r[-1], inverse)
            q[k] = c
            for j, t in enumerate(v):
                r[k + j] ^= self.mul(c, t)
            self.trim(r)
        return q, r

    def inverse_mod(self, u, v):
        a, b = v, u
        s, t = [], [1]
        while b:
            q, r = self.divide(a, b)
            a, b = b, r
            s, t = t, self.add(s, self.product(q, t))
        assert len(a) == 1
        x = self.product(s, [self.inv(a[0])])
        assert self.divide(self.product(u, x), v)[1] == [1]
        return x


def total(values):
    return reduce(xor, values, 0)


def matrix_trace(field, polynomial, modulus):
    # Diagonal of multiplication in the power basis, using the monic modulus.
    row = field.divide(polynomial, modulus)[1]
    result = 0
    for k in range(len(modulus) - 1):
        if k < len(row):
            result ^= row[k]
        if row:
            row = field.divide([0] + row, modulus)[1]
    return result


def finite_traces(m):
    n = next(s for s in range(2, m + 1) if pow(2, s, m) == 1)
    field = Field(n)
    zeta = field.primitive_mth(m)
    pw, mul, inv = field.power, field.mul, field.inv
    g = [comb(m, i) % 2 for i in range(m + 1)]
    h = g[:-1]
    groups = defaultdict(list)
    for j in range(1, (m + 1) // 2):
        z = pw(zeta, j)
        c = mul(z, inv(1 ^ z))
        p = pw(c, 2) ^ c
        alpha = pw(c, m)
        assert alpha == pw(c ^ 1, m) and inv(p) == z ^ inv(z)
        groups[alpha].append((p, c))
    eps = m // 2 % 2
    P = {a: total(p for p, c in pairs) for a, pairs in groups.items()}
    R = {a: total(inv(p) for p, c in pairs) for a, pairs in groups.items()}
    r = {a: len(pairs) % 2 for a, pairs in groups.items()}
    assert total(R.values()) == 1 and total(r.values()) == eps
    assert total(mul(r[a], inv(a)) for a in groups) == 1
    assert (
        total(mul(R[a] ^ r[a], inv(pw(a, 2))) for a in groups)
        == 1 ^ comb(2 * m - 1, m - 2) % 2
    )
    samples = [x for x in range(min(64, field.q)) if x not in groups][:5]
    assert len(samples) == 5
    traces = 0
    nonzero = 0

    for a, pairs in groups.items():
        L = P[a] ^ r[a] ^ R[a] ^ mul(1 ^ eps, pw(R[a], 2))
        A, B = {}, {}
        for b in groups:
            A[b] = (
                mul(P[a] ^ R[a], R[b])
                ^ mul(r[a], r[b])
                ^ mul(pw(R[a], 2), P[b] ^ r[b] ^ R[b])
            )
            B[b] = (
                pw(mul(P[a], R[b]), 2)
                ^ mul(r[a], r[b])
                ^ mul(pw(R[a], 2), P[b] ^ R[b] ^ pw(R[b], 2))
                ^ mul(r[a], pw(R[b], 2))
            )
            u = v = 0
            for p, c in pairs:
                for t, d in groups[b]:
                    for j in (d ^ c, d ^ c ^ 1):
                        u ^= mul(mul(pw(j, 3), pw(j ^ p, 2)), inv(mul(pw(p, 2), t)))
                        v ^= mul(mul(pw(j, 4), pw(j ^ p, 3)), inv(pw(mul(p, t), 2)))
            assert (u, v) == (A[b], B[b])
        nonzero += bool(L or any(A.values()) or any(B.values()))
        for s in samples:
            value = L
            for b in groups:
                t = mul(b, inv(s ^ b))
                value ^= mul(A[b], t) ^ mul(B[b], pw(t, 2))
            value = mul(pw(a, 2), value)
            observed = 0
            for p, c in pairs:
                F = field.add(g, field.product([c], h))
                fp = [F[i] if i % 2 else 0 for i in range(1, m + 1)]
                F[0] ^= s
                hp = total(pw(c, i - 1) for i in range(1, m, 2) if h[i])
                assert hp == mul(a, inv(p))
                ratio = field.product(field.product([hp], fp), field.inverse_mod(h, F))
                num = field.product(ratio, ratio)
                for _ in range(3):
                    num = field.product(num, [pw(c, 2), 1])
                observed ^= matrix_trace(field, num, F)
                traces += 1
            assert value == observed, (m, a, s, observed, value)
    assert (nonzero == 0) == ((m + 1) & m == 0)
    return field.n, field.f, zeta, len(groups), nonzero, traces


def check_orientation(m):
    L = 2 * m * m - 1
    assert gcd(L, 2 * m) == 1
    perm = [0]
    flips = 1
    for i in range(1, L // 2 + 1):
        r = (-2 * m * i) % L
        flips += int(2 * r > L)
        perm.append(min(r, L - r))
    assert sorted(perm) == list(range(len(perm)))
    sign = 0
    for j in range(1, len(perm)):
        while perm[j] != j:
            k = perm[j]
            perm[j], perm[k] = perm[k], perm[j]
            sign ^= 1
    assert flips % 2 == int(m % 4 == 1) and sign == (flips - 1) % 2
    if not m & (m + 1):
        assert sign == 1


@cache
def betti(m, j):
    degrees = [m, 2 * m] * (j - 1) + [1 + 2 * j * (j - 1)]
    r = len(degrees)
    # Coefficients of the original product through degree two.
    h = [1, 0, 0]
    for d in degrees:
        h[1] += d
        h[2] += d * h[1]
    series = sum(
        (-1) ** t * comb(r + i, t) * h[i - t] for i in range(3) for t in range(i + 1)
    )
    P = prod(degrees)
    s1, s2 = (
        (j - 1) * ((m - 1) ** p + (2 * m - 1) ** p) + (2 * j * (j - 1)) ** p
        for p in (1, 2)
    )
    assert 2 * series == 2 + s1 * s1 + s2
    assert P == (2 * m * m) ** (j - 1) * (1 + 2 * j * (j - 1))
    return P * series


def cyclic(m, j):
    def multiply(A, B):
        C = defaultdict(int)
        for (x, y), a in A.items():
            for (u, v), b in B.items():
                if x + u <= j and y + v <= j:
                    C[x + u, y + v] += a * b
        return C

    one = {(0, 0): 1}
    H = one
    for L in ({(1, 0): 1, (0, 1): m}, {(1, 0): 2 * m, (0, 1): 1}):
        geom = L.copy()
        for _ in range(2 * j - 1):
            geom = multiply({**one, **geom}, L)
        for _ in range(j - 1):
            H = multiply(H, geom)
    for _ in range(j - 1):
        H = multiply(H, {(0, 0): 1, (1, 0): -1, (0, 1): -1, (1, 1): 1})
    return H[j, j]


def cutoff(bound):
    a = Fraction(bound) ** 2
    n = max(3, a.numerator.bit_length() - a.denominator.bit_length())
    n += 1 - n % 2
    if 1 << n <= a:
        n += 2
    assert a < 1 << n and (n == 3 or 1 << (n - 2) <= a)
    return n


def rank_check(M, N):
    # Scale both rational bounds on the alternating series by 2*(M+2)!.
    a = 0
    for j in range(1, M + 1):
        a = j * a + (-1) ** (j + 1)
    main = (a + (M == N)) * (M + 1) * (M + 2)
    other = a * (M + 1) + (-1) ** M
    ends = (other * (M + 2), other * (M + 2) - (-1) ** M)
    if M % 2:
        assert main > max(ends)
    else:
        assert main < min(ends)


def parameters(m, alt):
    N = m * m
    M = N - (2 if alt else int(m % 4 == 1))
    rank_check(M, N)
    B = {j: betti(m, j) for j in range(2, N + 1)}
    c2, c3 = cyclic(m, 2), cyclic(m, 3)
    assert c2 == 4 * m**4 + 12 * m**3 + 2 * m * m + 3 * m
    assert c3 == 32 * m**6 + 96 * m**5 + 64 * m**4 + 84 * m**3 + 8 * m * m + 6 * m
    e2, e3 = B[2] - 1, B[3] - 1
    gap = Fraction(39, 100) - Fraction(1, 3)
    gap2 = Fraction(1, 16) - Fraction(1, 24)
    old = (
        cutoff(Fraction(3 * e2 + e3, 12) / gap),
        cutoff(Fraction(2 * e2 + e3, 16) / gap2),
    )
    new = (
        cutoff(c2),
        cutoff(Fraction(9 * c2 + c3, 12) / gap),
        cutoff(Fraction(8 * c2 + c3, 16) / gap2),
    )
    if m == 5:
        assert (B[2], B[3], c2, c3) == (50500, 28990000, 4065, 850730)
        assert old == (51, 53) and new == (25, 41, 43)
    sM = cM = 1 + (M == N)
    nM = cutoff(Fraction(B[M] - sM, cM))
    return [m, N, "A" if alt else "S", M, B[2], B[3], c2, c3, *new, nM]


def field_table(n):
    field = Field(n)
    L = field.q - 1
    for g in range(2, field.q):
        log = [-1] * field.q
        powers = []
        t = 1
        while log[t] == -1:
            log[t] = len(powers)
            powers.append(t)
            t = field.mul(g, t)
        if len(powers) == L:
            assert t == 1
            return log, powers
    raise AssertionError("no primitive element")


def census(n, rows):
    log, powers = field_table(n)
    q, sigma = 2**n, 1 << ((n + 1) // 2)
    for row in rows:
        m, N, group, M, _, _, c2, c3, *_ = row
        d = 1 + m * sigma
        values = [0] + [powers[(d * l) % (q - 1)] for l in log[1:]]
        pairs = Counter(values[x] ^ values[x + 1] for x in range(0, q, 2))
        profile = Counter(pairs.values())
        profile[0] = q - len(pairs)
        assert max(profile) <= M and sum(r * k for r, k in profile.items()) == q // 2
        W = sum((r % 2) * k for r, k in profile.items())

        def raw(j, p=profile):
            return sum((2 * r) ** j * k for r, k in p.items())

        counts = [1]
        for j in range(1, max(3, max(profile)) + 1):
            counts.append(counts[-1] * 2 * j)
        A = [
            counts[j] * sum(comb(r, j) * k for r, k in profile.items())
            for j in range(len(counts))
        ]
        assert (
            A[:2] == [q, q]
            and raw(2) == A[2] + 2 * q
            and raw(3) == A[3] + 6 * A[2] + 4 * q
        )
        assert (raw(2) - 3 * q) ** 2 <= c2 * c2 * q and (
            raw(3) - 11 * q
        ) ** 2 <= c3 * c3 * q
        assert max(0, 12 * W - 4 * q) ** 2 <= (9 * c2 + c3) ** 2 * q
        assert max(0, q - 16 * profile[2]) ** 2 <= (8 * c2 + c3) ** 2 * q
        assert W * 12 <= 6 * q - 3 * A[2] + A[3] and 16 * profile[2] >= 2 * A[2] - A[3]
        for j in range(2, N + 1):
            s = 1 << ((j == N) + (group == "A" and j >= N - 1))
            c = s if j <= M else 0
            a = A[j] if j < len(A) else 0
            assert (a - c * q) ** 2 <= (betti(m, j) - s) ** 2 * q
    return len(rows)


def main():
    for m in range(5, 256, 2):
        check_orientation(m)
        for j in (2, 3):
            c = cyclic(m, j)
            if j == 2:
                assert c == 4 * m**4 + 12 * m**3 + 2 * m * m + 3 * m
            else:
                assert (
                    c
                    == 32 * m**6 + 96 * m**5 + 64 * m**4 + 84 * m**3 + 8 * m * m + 6 * m
                )
        if m == 5:
            assert (
                Fraction(5 * 8, 7) < 6
                and min((k - 3) * (25 - 4 * k) for k in (4, 5)) > 6
            )
        if m >= 9:
            b = Fraction(m * (m - 1), 4) + 2
            assert 2 * m <= b
            assert min((k - 3) * (m * m - 4 * k) for k in (4, b)) > 6
        if m % 4 == 3:
            assert (comb(2 * m - 1, m - 2) % 2 == 1) == (m & (m + 1) == 0)
    print(
        "126 ordering permutations, 252 cyclic coefficients and support inequalities checked"
    )
    rows = []
    nr = 0
    for m in range(5, 32, 2):
        _n, _f, _zeta, size, nonzero, traces = finite_traces(m)
        assert 1 <= size <= (m - 1) // 2 and (size == 1) == (nonzero == 0)
        nr += traces
        rows.append(parameters(m, not nonzero))
    with (HERE / "thresholds.csv").open() as stream:
        reader = csv.reader(stream)
        assert next(reader) == [
            "m",
            "pairs",
            "group",
            "cap",
            "B2",
            "B3",
            "C2",
            "C3",
            "n_exclude",
            "n_rank",
            "n_two",
            "n_cap",
        ]
        assert list(reader) == [list(map(str, row)) for row in rows]
    print(
        f"{nr} multiplication traces, {len(rows)} threshold rows and {betti.cache_info().currsize} Betti series checked"
    )
    number = sum(census(n, rows) for n in range(3, 16, 2))
    print(f"{number} full derivative distributions checked through degree 15")


if __name__ == "__main__":
    main()
