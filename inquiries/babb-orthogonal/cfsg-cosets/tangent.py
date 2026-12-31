"""Tangent-map determinant examples and the degree-seven collision."""
from itertools import product
from math import gcd


def degree_seven():
    def times_x(v):
        w = v << 1
        return w ^ 0x83 if w >= 128 else w

    orbit = [1]
    for _ in range(126):
        orbit.append(times_x(orbit[-1]))
    assert set(orbit) == set(range(1, 128)) and times_x(orbit[-1]) == 1

    def power(x, j):
        return orbit[orbit.index(x) * j % 127]

    shift = 1 << pow(5, -1, 7)
    p = (1 - shift**2 + shift**3) % 127
    q = (1 - shift + shift**3) % 127
    d = p * pow(q, -1, 127) % 127
    assert (shift, p, q, d) == (8, 68, 124, 62)
    assert gcd(d-1, 127) == 1
    for u in (28, 44):
        assert power(u, d) ^ power(u+1, d) == 111


def determinant(a):
    """Fraction-free elimination, with pivoting."""
    n = len(a)
    sign = prev = 1
    for k in range(n-1):
        i = next((i for i in range(k, n) if a[i][k]), None)
        if i is None:
            return 0
        if i != k:
            a[i], a[k] = a[k], a[i]
            sign = -sign
        for i in range(k+1, n):
            for j in range(k+1, n):
                u = a[i][j]*a[k][k] - a[i][k]*a[k][j]
                a[i][j], rem = divmod(u, prev)
                assert not rem
        prev = a[k][k]
    return sign * a[-1][-1]


def value(f, order):
    """Compute directly from rho, its inverse modulo two and the given order."""
    n = len(f)
    assert sorted(order) == list(range(n))
    b = [-f[0] - 2*sum(f[1:])]
    for v in f[1:]:
        b.append(b[-1] + v)
    assert b[0]-2*b[-1] == f[0] and b[0] % 2
    mu = [1]
    for i in range(1, n):
        mu.append(sum(b[i-j]*mu[j] for j in range(i)) % 2)

    def coeff(i, j):
        return (1 + (j < i)) * b[(j-i) % n]

    a = []
    for i in range(n-1):
        t = next(j for j in order if j == i or (j > i and mu[j-i-1]))
        a.append([int(h == i+1) + coeff(i, h) - coeff(t, h)
                  for h in range(1, n)])
    return determinant(a)


def cycle(f):
    """Reach zero or a neighbor, shorten by chords, and rotate across a long edge."""
    n = len(f)
    steps = {j-1 for j in range(3, n) if f[j]}
    h = min(steps)
    v = [0]
    while True:
        u = (v[-1]+h) % n
        if u:
            v.append(u)
        if u in (0, 1, n-1):
            break
    assert sum((i+1) % n in v for i in v) <= 1
    while True:
        m = len(v)
        shorten = next(((i, d) for i in range(m) for d in range(2, m)
                        if (v[(i+d) % m]-v[i]) % n in
                        (steps if d == m-1 else steps | {1, n-1})), None)
        if not shorten:
            break
        i, d = shorten
        v = [v[i]] + [v[(i+j) % m] for j in range(d, m)]
    for i, j in zip(v, v[1:]+v[:1]):
        if (j-i) % n in steps:
            gap = next((i+l) % n for l in range(1, (j-i) % n)
                       if (i+l) % n not in v)
            return {(a-1-gap) % n for a in v}
    raise AssertionError("No long step")


def order_for(f):
    """Construct the particular valuation order used in the proof."""
    n = len(f)
    t = next(j for j in range(2, n) if f[j])
    m, e, s = f[0], f[t], t-1

    def runs(indices):
        a = list(range(n))
        for i in sorted(indices):
            if i-1 not in indices:
                j = i+1
                while j in indices:
                    j += 1
                a[i:j+1] = reversed(a[i:j+1])
        return a

    if abs(e) > 1 or abs(m) > 1:
        chosen = range(t)
    elif s == 1:
        chosen = cycle(f)
    else:
        p = n+1-max(j for j in range(2, n) if f[j])
        d = p % s
        if p <= s:
            chosen = [0, *range(p, s+1)]
        elif p == s+1:
            if f[p+1] != 1-e:
                return [p+1, *range(1, p+1), 0, *range(p+2, n)]
            if m != 1:
                return [p+1, 2, 1, *range(3, p+1), 0, *range(p+2, n)]
            if e != 1:
                return [*range(p+1, 0, -1), 0, *range(p+2, n)]
            chosen = [0, *range(2, p+2)]
        elif d == 0:
            chosen = range(0, p+1, s)
        elif d >= 2:
            chosen = [0, *range(d, s+1), *range(s+d, p+1, s)]
        elif s == 2:
            j = next((j for j in range(4, p+2, 2) if f[j]), None)
            if j is not None:
                chosen = [0, *range(j-1, p+1, 2)]
            elif f[5]:
                chosen = [0, 3, *range(4, 6), *range(7, p+1, 2)]
            else:
                return [*range(6, -1, -1), *range(7, n)]
        elif p >= 3*s+1:
            chosen = [0, s-1, s, 2*s-1, *range(2*s+1, 3*s),
                      *range(3*s+1, p+1, s)]
        elif f[2*s+2]:
            chosen = [0, p]
        elif f[2*s]:
            chosen = [0, *range(s+1, 2*s), p]
        else:
            chosen = [0, *range(s-1, 2*s), p]
    return runs(chosen)


def check():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    degree_seven()
    count = 0
    for n in range(4, 10):
        for m in (-1, 1):
            for tail in product((-1, 0, 1), repeat=n-2):
                f = (m, -1) + tail
                if not any(tail[1:]) or f == (1, -1, 0, 1, 0):
                    continue
                assert abs(value(f, order_for(f))) > 1, f
                count += 1
    # Also exercise the changes of case at every pair of extreme indices.
    for n in range(10, 22):
        for i in range(2, n):
            for j in range(max(3, i), n):
                f = [1, -1] + [0]*(n-2)
                f[i] = f[j] = 1
                assert abs(value(f, order_for(f))) > 1, f
                count += 1
    print("Degree-seven collision and", count, "tangent determinant examples verified")


if __name__ == "__main__":
    check()
