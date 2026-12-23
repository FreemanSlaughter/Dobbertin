"""Pure Python checks of the middle-run theorem in small odd dimensions."""
from collections import Counter
import csv, sys


def multiply(x, y, modulus):
    n = modulus.bit_length() - 1
    value = 0
    while y:
        if y & 1:
            value ^= x
        x <<= 1
        if x >> n:
            x ^= modulus
        y >>= 1
    return value


def power(x, d, modulus):
    value = 1
    while d:
        if d & 1:
            value = multiply(value, x, modulus)
        x = multiply(x, x, modulus)
        d >>= 1
    return value


def gcd(x, y):
    while y:
        while x.bit_length() >= y.bit_length():
            x ^= y << (x.bit_length() - y.bit_length())
        x, y = y, x
    return x


def irreducible(modulus):
    # Any proper factorization has an irreducible factor of degree i <= n/2,
    # which divides X^(2^i)+X.
    n = modulus.bit_length() - 1
    y = 2
    for i in range(1, n // 2 + 1):
        y = multiply(y, y, modulus)
        if gcd(y ^ 2, modulus) != 1:
            return False
    return True


def kappa(n):
    a, b = -2, 1
    for _ in range(n):
        a, b = b, -b-2*a
    return a


def predicted(n, t):
    q = 1 << n
    base, rem = divmod(q + 1 - 3*kappa(n), 12)
    assert rem == 0
    return q//2 - base - 2*(n % 3 == 0 and t in (n//2, n-2))


def match_rows(path):
    # The scan retains the smaller of a rotation class and its inverse class.
    # The derivative pair spectrum is unchanged by either transformation.
    count = 0
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            n = int(row["n"])
            if n < 5 or n % 2 == 0:
                continue
            for d in (int(row["d"]), int(row["inverse"])):
                t = d.bit_count()
                if t in (3, n-2, n//2, n//2+2) and d == (1 << t)-1:
                    assert int(row["rank"]) == predicted(n, t)
                    count += 1
    print(f"Matched {count} run representatives in {path}")


def check(n, p, example):
    q = 1 << n
    m = n // 2
    modulus = q | p
    assert irreducible(modulus)

    # Tabulate squaring, absolute trace and the half-length sum A_m.
    squares = [multiply(x, x, modulus) for x in range(q)]
    trace = [0] * q
    half = [0] * q
    for x in range(q):
        t = x
        for i in range(n):
            trace[x] ^= t
            if i < m:
                half[x] ^= t
            t = squares[t]
        assert trace[x] in (0, 1)

    good = set()
    for x in range(1, q):
        if trace[x]:
            y = power(x, q - 2, modulus)
            if not trace[y] and trace[multiply(half[x], y, modulus)]:
                good.add(x)
    if example is not None:
        assert example in good
    assert len(good) % 3 == 0
    k = sum(1-2*trace[x ^ power(x, q-2, modulus)] for x in range(1,q))
    assert k == kappa(n)
    assert 8 * len(good) == q + 1 - 3*k

    spectra = []
    for t in (m, m+2, 3, n-2):
        d = (1 << t) - 1
        counts = Counter(power(x, d, modulus) ^ power(x^1, d, modulus)
                         for x in range(0, q, 2))
        # Rank equals the number of derivative values of odd pair multiplicity.
        rank = sum(v % 2 for v in counts.values())
        defect = q//2 - predicted(n, t)
        assert q // 2 - rank == defect
        spectra.append(Counter(counts[b] for b in range(2, q)))
        print(f"n={n}, t={t}, |B|={len(good)}, rank={rank}, defect={defect}")
    assert all(s == spectra[0] for s in spectra)


if __name__ == "__main__":
    for data in [(5, 5, None), (7, 3, 3), (9, 17, 13), (11, 5, 15),
                 (13, 27, 23), (15, 3, None)]:
        check(*data)

    for path in sys.argv[1:]:
        match_rows(path)
