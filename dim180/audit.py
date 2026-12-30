"""Independent checks of the dimension-180 lift and five local projections.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd, isqrt, prod
from pathlib import Path
import sys

m = 90
q = 1 << m
M, N = q - 1, q + 1
F = q + 45
FACTORS = [29247661, 54001, 1321, 181, 109, 61, 41, 37, 25, 13]
SMALL = {6: [13], 10: [25, 41], 18: [37, 109]}


def primes(n):
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
    if n > 1:
        yield n


def rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def multiply(a, b):
    z = 0
    while b:
        if b & 1:
            z ^= a
        a <<= 1
        b >>= 1
    return rem(z, F)


def pair_product(x, y):
    # Literal multiplication in F_q[w]/(w^2 + 9w + 1).
    a, b = x
    u, v = y
    t = multiply(b, v)
    return multiply(a, u) ^ t, multiply(a, v) ^ multiply(b, u) ^ multiply(9, t)


def power(j):
    z, w = (1, 0), (0, 1)
    while j:
        if j & 1:
            z = pair_product(z, w)
        w = pair_product(w, w)
        j >>= 1
    return z


def check_field():
    x = 2
    for i in range(1, m + 1):
        x = multiply(x, x)
        if i < m and m % i == 0:
            a, b = x ^ 2, F
            while b:
                a, b = b, rem(a, b)
            assert a == 1
    assert x == 2
    assert prod(FACTORS) == N and power(q) == (9, 1) and power(N) == (1, 0)
    for h in FACTORS:
        p, = primes(h)
        assert gcd(N // h, h) == 1 and power(N // p) != (1, 0)


def polynomial(r):
    # The trace of w^(N/H) generates the degree-r subfield.
    H = (1 << r) + 1
    assert N % H == 0 and (m // r) % 2
    a, b = power(N // H)
    u, v = power(N - N // H)
    assert b == v
    y = x = a ^ u
    coeff = [1]
    for i in range(r):
        assert i == 0 or x != y
        coeff = [z ^ multiply(x, t) for z, t in zip([0] + coeff, coeff + [0])]
        x = multiply(x, x)
    assert x == y and set(coeff) <= {0, 1}
    return sum(t << i for i, t in enumerate(coeff))


def small_projection(r, factors, restrictions, local):
    # A derivative value in this subfield has any F_q preimages in it:
    # r-Frobenius permutes one pair, and its order m/r is odd.
    Q, L, H = 1 << r, (1 << r) - 1, (1 << r) + 1
    P = polynomial(r)

    def step(x):
        return (x << 1) ^ (P if x >> (r - 1) else 0)

    def mul(x, y):
        a = 0
        while y:
            if y & 1:
                a ^= x
            y >>= 1
            x = step(x)
        return a

    def fpow(x, k):
        a = 1
        while k:
            if k & 1:
                a = mul(a, x)
            x = mul(x, x)
            k >>= 1
        return a

    ps = list(primes(L))
    g = next(x for x in range(2, Q) if all(fpow(x, L // p) != 1 for p in ps))
    exp = [1] * L
    log = [-1] * Q
    for i in range(1, L):
        exp[i] = mul(exp[i - 1], g)
    for i, x in enumerate(exp):
        assert x != 0 and log[x] == -1
        log[x] = i
    C = [0, 2]
    for j in range(2, H):
        C.append(step(C[-1]) ^ C[-2])
    assert C[1:] == C[:0:-1] and 0 not in C[1:]
    for name, e in restrictions.items():
        k = e % L
        assert k != 0
        y = [0] + [exp[(i * k) % L] for i in log[1:]]
        image = {y[i] ^ y[i + 1] for i in range(0, Q, 2)}
        assert len(image) == Q // 2
        for h in factors:
            assert H % h == 0
            v = {t for t in range(1, h // 2 + 1) if gcd(t, h) == 1}
            for j in range(1, h // 2 + 1, 2):
                w = j * (H // h)
                d = k * log[C[w]]
                v = {t for t in v if exp[(log[C[w*t % H]] - d) % L] not in image}
            assert len(v) == local[name, h], (name, h, sorted(v), local[name, h])
    print('checked direct images in degree', r, 'for factors', *factors)


def orbit(d, n):
    return {(d << i) % ((1 << n) - 1) for i in range(n)}


def dob(n):
    return ((1 << n) - 1) // ((1 << (n // 5)) - 1) - 2


def standard(n):
    powers = orbit(dob(n), n)
    for k in range(1, n):
        if gcd(k, n) == 1:
            t = 1 << k
            powers |= orbit(t + 1, n) | orbit(t*t - t + 1, n)
    return powers


def verify(path, fast):
    check_field()
    lines = iter(path.read_text().splitlines())
    if not fast:
        assert next(lines) == 'm=90 tail=45 generator=9'
    visited = retained = 0
    base, top, restrictions, local = set(), set(), {}, {}

    def add(e, exponents):
        row = orbit(e, m)
        assert len(row) == m and not row & base
        base.update(row)
        for d in exponents:
            assert d % M == e and gcd(d, M*N) == 3
            lifts = orbit(d, 2*m)
            assert len(lifts) == 2*m and not lifts & top
            top.update(lifts)

    K = [i for i in range(1, m//2) if gcd(i, m) == 1]
    assert len(K) == 12
    for i in K:
        s = 1 << i
        # All Gold restrictions, including the extra Kasami lift of the cube.
        add(1+s, [1+s, q+s] + ([(5-2*q) % (M*N)] if i == 1 else []))
    assert len(top) == 25 * 180
    for i in K[1:] + [1]:
        if i == 1:
            name = 'D1'
            e = dob(m)
            t = dob(2*m) % N
            expected = {min(t, N-t)}
        else:
            name = f'K{i}'
            s = 1 << i
            e = s*s - s + 1
            expected = {e, s*s + s + 1}
        restrictions[name] = e
        header, text = next(lines).split(' : ')
        label, *steps = header.split()
        assert label == name
        if fast:
            rows, total, pending = map(int, steps)
            assert rows == len(expected)
            assert total == rows * FACTORS[0] and rows <= pending <= total
            visited += total
            retained += pending
            n, period = rows, N
        else:
            assert len(steps) == len(FACTORS)
            n, period = 0, 1
            for h, step in zip(FACTORS, steps):
                v, count, joined = map(int, step.split('/'))
                period *= h
                assert v == h and 1 <= count <= h//2
                assert (joined == count if n == 0 else 1 <= joined <= 2*n*count)
                assert len({min(t%h, -t%h) for t in expected}) <= count
                assert len({min(t%period, -t%period) for t in expected}) <= joined
                n = joined
                local[name, h] = count
        values = list(map(int, text.split()))
        assert period == N and n == len(values) and values == sorted(expected)
        lifts = []
        for t in values:
            d = e + M * ((t-e)*pow(M, -1, N) % N)
            assert 0 < t <= N//2 and d % N == t
            lifts.append(d)
        add(e, lifts)
    assert next(lines, None) is None
    assert base == standard(90) and len(base) == 24*90
    assert top == standard(180) and len(top) == 48*180
    print('base classes', len(base)//90, 'powers', len(base))
    print('lift classes', len(top)//180, 'powers', len(top))
    if fast:
        print("moment filters visited", visited, "passed to final field tests", retained)
        return
    for r, factors in SMALL.items():
        small_projection(r, factors, restrictions, local)
    print('independent local counts', len(restrictions)*sum(map(len, SMALL.values())))


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable Python assertions')
    if sys.argv[1:] not in ([], ['fast']):
        raise ValueError('usage: python3 audit.py [fast]')
    fast = len(sys.argv) == 2
    verify(Path(__file__).with_name('fast.txt' if fast else '90.txt'), fast)
