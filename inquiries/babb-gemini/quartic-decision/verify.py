"""Arithmetic checks and a finite-field model for the fixed point construction."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, factorial, gcd

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def bounds():
    H = 1 << 48000
    P = 1 << 1024
    assert 2 * P**2 * (4096 * P**4) ** 11 == 1 << 47237 < H
    assert 6 * P <= H and 14 * P < H and 2**266 < H
    # d = H(3H+2)2^(2H) >= H(3H+2). Use the lower bound at
    # the large endpoint and exact values for the smaller heights.
    for h in [*range(2, 257), H]:
        N = 2 * h
        d = h * (3 * h + 2)
        if h != H:
            d *= 1 << N
        assert d >= N + 2 and d >= 4 and d >= h
        assert (4 * (N + 1)).bit_length() <= d
        assert N + 2 + 3 * N * d <= 4 * N * d
        assert 2 * h * 4 * N * d == 16 * h * h * d
        assert 16 * h * h * d > 7 * h and 16 * h * h * d > h * h
        assert (16 * d**3).bit_length() <= 16 * d * d - 1
        assert (d + 1) * d + d * (8 * d + 3) == 9 * d * d + 4 * d <= 16 * d * d - 1
    print("Verified the height, degree, Betti and final size comparisons.")


def hypersurfaces():
    count = 0
    for r in range(1, 32):
        for a in range(1, 65):
            total = 0
            for j in range(r):
                value = a * sum(
                    (-1) ** k * comb(1 + j, k) * a ** (j - k) for k in range(j + 1)
                )
                value -= int(j > 0) * (-1) ** j
                assert value == ((a - 1) ** (j + 1) if j else a)
                total += value
            assert total <= a**r
            count += 1
    print("Checked", count, "hypersurface Betti bounds from the coefficient formula.")


def sieve():
    for d in range(1, 65):
        D = 1 << d
        X = D ** (8 * d + 3)
        assert sum(D**j for j in range(8 * d)) <= D ** (8 * d)
        assert Fraction(d ** (8 * d), factorial(8 * d)) < Fraction(1, 2 ** (8 * d))
        assert X * (Fraction(1, D) - Fraction(1, 2 ** (8 * d))) - D ** (8 * d) > 0
    count = 0
    for d in range(1, 8):
        D = 1 << d
        primes = [q for q in range(2, D + 1) if all(q % k for k in range(2, q))]
        for e in range(1, 17):
            qs = [q for q in primes if e % q]
            step = e ** (d + 1)
            for a in range(1, 125):
                t = 1
                while any((a + t * step) % q == 0 for q in qs):
                    t += 1
                assert t <= D ** (8 * d + 3)
                n = a + t * step
                z = (-a) % e
                k0 = (a + z) // e
                k1 = (n + z) // e
                for h in range(1, D + 1):
                    if n % h == 0:
                        assert e**d % h == 0 and (k1 - k0) % h == 0
                        assert (e * (k1 % h) - z) % h == 0
                count += 1
    print("Verified", count, "sieve and obstruction-transfer examples.")


def cycles():
    count = 0
    for e in range(1, 18):
        for z in range(e):
            for h in range(1, 48):
                for c in range(h):
                    if (e * c - z) % h:
                        continue
                    for k in range(z + 1, z + 1 + h):
                        step = (e - 1) * c + k - z
                        assert (step % h == 0) == (k % h == c)
                        assert (e * step - (e * k - z)) % h == 0
                        count += 1
    print("Verified", count, "cycle actions, including nonunit multipliers.")


def rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def field(n):
    q = 1 << n
    mod = next(
        m
        for m in range(q + 1, 2 * q, 2)
        if all(rem(m, f) for f in range(3, 1 << (n // 2 + 1), 2))
    )

    def mul(x, y):
        a = 0
        while y:
            if y & 1:
                a ^= x
            x <<= 1
            if x >= q:
                x ^= mod
            y >>= 1
        return a

    # Construct logs only for the direct power check. The row computation
    # below uses polynomial multiplication and repeated squaring.
    for gen in range(2, q):
        x = 1
        powers = [1]
        while (x := mul(x, gen)) != 1:
            powers.append(x)
        if len(powers) == q - 1:
            break
    assert len(set(powers)) == q - 1 and 0 not in powers
    logs = {x: i for i, x in enumerate(powers)}

    def power(x, i):
        return powers[(logs[x] * i) % (q - 1)] if x else 0

    frob = [list(range(q))]
    for _ in range(n):
        frob.append([mul(x, x) for x in frob[-1]])
    assert frob[0] == frob[-1]
    return mul, power, frob


def field_tests():
    configs = points = hits = ngcd = 0
    for n in range(4, 11):
        mul, power, F = field(n)
        q = 1 << n
        supports = list(combinations(range(1, n), 3))
        for e in range(1, 6):
            z = (-n) % e
            k = (n + z) // e
            if k <= z:
                continue
            for b in supports[:: max(1, len(supports) // 8)]:
                S = (0,) + b
                # Use a mix of floor and ceiling to include slopes e.
                slopes = [(e * s + (idx % 2) * (n - 1)) // n for idx, s in enumerate(S)]
                cs = [s - a * k for s, a in zip(S, slopes)]
                shift = min(cs)
                u = [c - shift for c in cs]
                assert all(0 <= a <= e for a in slopes)
                assert all(
                    c * e + a * z == e * s - a * n for s, c, a in zip(S, cs, slopes)
                )
                d = sum(1 << ((s - shift) % n) for s in S)
                fibers = Counter()
                for x in range(q):
                    X = [F[(j * k) % n][x] for j in range(e)]
                    extended = X + [F[z][y] for y in X]
                    # Check R, then the e individual rows.
                    assert [F[(k - z) % n][extended[j + e - 1]] for j in range(e)] == X
                    derivative = power(x, d) ^ power(x ^ 1, d)
                    for j in range(e):
                        a = b1 = 1
                        for v, t in zip(slopes, u):
                            y = F[t % n][extended[j + v]]
                            a = mul(a, y)
                            b1 = mul(b1, y ^ 1)
                        assert a ^ b1 == F[(j * k) % n][derivative]
                    fibers[derivative] += 1
                    points += 1
                assert all(v % 2 == 0 for v in fibers.values())
                hits += int(max(fibers.values()) == 2)
                configs += 1
                ngcd += int(gcd(n, e) > 1)
    assert 0 < hits < configs and 0 < ngcd < configs
    print(
        "Verified",
        configs,
        "fixed systems on",
        points,
        "inputs, including",
        ngcd,
        "with noninvertible multiplier and",
        hits,
        "APN test instances.",
    )


if __name__ == "__main__":
    bounds()
    hypersurfaces()
    cycles()
    sieve()
    field_tests()
