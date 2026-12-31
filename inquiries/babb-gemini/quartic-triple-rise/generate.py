"""Deterministically construct the two-site Jacobian certificates."""

import random
from functools import cache
from gzip import GzipFile
from itertools import permutations
from math import gcd
from pathlib import Path


def fields():
    x = 1
    pw = []
    for i in range(127):
        pw.append(x)
        x <<= 1
        if x & 128:
            x ^= 131
    assert x == 1 and len(set(pw)) == 127
    log = [127] * 128
    for i, z in enumerate(pw):
        log[z] = i
    return pw * 5, log


P, L = fields()


# Solve monomial conditions in the order-127 cyclic group.
def solve(n, rows, rnd):
    piv = {}
    for row in rows:
        v = {}
        for c in row:
            v[c] = v.get(c, 0) + 1
        while v:
            i = min(v)
            if i not in piv:
                k = pow(v[i], -1, 127)
                piv[i] = {j: k * b % 127 for j, b in v.items()}
                break
            k = v[i]
            for j, b in piv[i].items():
                a = (v.get(j, 0) - k * b) % 127
                if a:
                    v[j] = a
                else:
                    v.pop(j, None)
    x = [rnd.randrange(1, 127) for _ in range(n)]
    for i in sorted(piv, reverse=True):
        x[i] = (-sum(x[j] * b for j, b in piv[i].items() if j != i)) % 127
    assert all(sum(x[j] for j in row) % 127 == 0 for row in rows)
    return x


def binaryrank(rows):
    piv = {}
    for row in rows:
        x = 0
        for i in row:
            x ^= 1 << i
        while x:
            k = x & -x
            if k not in piv:
                piv[k] = x
                break
            x ^= piv[k]
        if not x:
            return False
    return True


# Unaffected rows of a general, possibly dense derivative matrix.
def rank(z, allrows, t):
    piv = {}
    for row in allrows:
        if t in row:
            continue
        a = sum(z[j] for j in row)
        v = {}
        for j in row[:3]:
            b = P[a - z[j]] ^ 1
            if b:
                v[j] = L[b]
        while v:
            i = min(v)
            if i not in piv:
                k = v[i]
                piv[i] = {j: (b - k) % 127 for j, b in v.items()}
                break
            k = v[i]
            for j, b in piv[i].items():
                a = (P[v[j]] if j in v else 0) ^ P[k + b]
                if a:
                    v[j] = L[a]
                else:
                    v.pop(j, None)
        if not v:
            return False
    return True


def constraints(rows, t):
    partial = []
    extra = []
    for row in rows:
        if t in row:
            R = list(row)
            R.remove(t)
            if R.count(t) == 1:
                R.remove(t)
            if t not in R:
                partial.append(R)
            else:
                extra.append(R)
    return partial, extra


def witness(n, A, B, C, tries=15):
    D = [0, A, B, C, C]
    rows = [[(r + a) % n for a in D] for r in range(n)]
    one, extra = constraints(rows, 0)
    if not binaryrank(one):
        return "rank"
    rnd = random.Random(10000000 * n + 10000 * A + 100 * B + C)
    diff = {(x - y) % n for x in D for y in D}
    state = "nospace"
    for t in range(1, (n + 1) // 2):
        if t in diff or gcd(t, n) != 1:
            continue
        other, plus = constraints(rows, t)
        for j in range(tries):
            z = solve(n, one + extra + other + plus, rnd)
            if any(v == 0 for v in z):
                if state == "nospace":
                    state = "zero"
                continue
            if not rank(z, rows, 0):
                if state != "two":
                    state = "one"
                continue
            if not rank(z, rows, t):
                state = "two"
                continue
            return (t, z)
    return state


def reps(p):
    seen = set()
    for b in range(2, p):
        for c in range(p):
            if (b, c) in seen:
                continue
            yield (b, c)
            for i, j, k in permutations([0, 1, b]):
                if gcd(j - i, p) == 1:
                    a = pow(j - i, -1, p)
                    seen.add(((k - i) * a % p, (c - i) * a % p))


# A binary inverse makes sparse specializations cheap even for six-digit indices.
@cache
def circ(n, a, b):
    f, g = 1 + (1 << a) + (1 << b), 1 + (1 << n)
    x, y = 1, 0
    while g:
        if f.bit_length() < g.bit_length():
            f, g, x, y = g, f, y, x
        k = f.bit_length() - g.bit_length()
        f ^= g << k
        x ^= y << k
        if not f:
            break
    if g != 1:
        return None
    z = y
    while z >> n:
        z ^= (1 << z.bit_length() - 1) + (1 << (z.bit_length() - 1 - n))
    s = z ^ (z << a) ^ (z << b)
    assert ((s & ((1 << n) - 1)) ^ (s >> n)) == 1
    return z


def sparse_solve(rows, rnd):
    sites = sorted({j for row in rows for j in row})
    index = {x: i for i, x in enumerate(sites)}
    sub = [[index[j] for j in row] for row in rows]
    return dict(zip(sites, solve(len(sites), sub, rnd)))


# Rank after right multiplication by the binary inverse.
def reduced(z, n, D, t, inv):
    active = {(t - j) % n for j in D}
    K = {(i - D[-1]) % n for i in z}
    cols = sorted(active | K)
    piv = {}
    for i in sorted(K - active):
        row = [(i + j) % n for j in D]
        line = [1 if j == i else 0 for j in cols]
        for a in range(3):
            other = row[:a] + row[a + 1 :]
            if not all(j in z for j in other):
                continue
            coeff = P[sum(z[j] for j in other)]
            for k, j in enumerate(cols):
                if inv >> ((j - row[a]) % n) & 1:
                    line[k] ^= coeff
        while any(line):
            k = next(r for r, u in enumerate(line) if u)
            if k not in piv:
                piv[k] = line
                break
            y = piv[k]
            r = L[line[k]] + 127 - L[y[k]]
            for j, u in enumerate(y):
                if u:
                    line[j] ^= P[r + L[u]]
        if not any(line):
            return False
    return True


def find(n, a, b, c, rng=range(1, 20), tries=1, seed=0):
    D = [0, a, b, c, c]
    inv = circ(n, a, b)
    if inv is None:
        return "singular"

    def cons(t):
        rows = [[(t + x - i) % n for x in D] for i in sorted(set(D))]
        return constraints(rows, t)

    one, more = cons(0)
    if not binaryrank(one):
        return "rank"
    diff = {(i - j) % n for i in D for j in D}
    rnd = random.Random(seed)
    state = "no"
    for t in rng:
        if not 0 < t < n or t in diff or gcd(t, n) != 1:
            continue
        two, plus = cons(t)
        for j in range(tries):
            z = sparse_solve(one + more + two + plus, rnd)
            if 0 in z.values():
                if state == "no":
                    state = "zero"
                continue
            if not reduced(z, n, D, 0, inv):
                if state != "right":
                    state = "left"
                continue
            if not reduced(z, n, D, t, inv):
                state = "right"
                continue
            return t, z
    return state


def primes(limit):
    return [
        p
        for p in range(3, limit + 1, 2)
        if all(p % j for j in range(2, int(p**0.5) + 1))
    ]


def jobs(which):
    for p in primes(151):
        if which == 1:
            for b, c in reps(p):
                yield p, 1, b, c
        if which == 2:
            for n in [p * p] + ([p**3] if p <= 5 else []):
                for b in range(1, (p + 1) // 2):
                    for c in range(p):
                        yield n, 1, b * (n // p), c * (n // p)
        if which == 3:
            for q in primes(max(151, 5 * p)):
                if q > p:
                    yield p * q, p, q, 0


EXCEPT = {
    (3, 1, 2, 0),
    (5, 1, 2, 0),
    (5, 1, 2, 1),
    (5, 1, 2, 3),
    (7, 1, 2, 1),
    (7, 1, 2, 3),
    (7, 1, 2, 4),
    (7, 1, 3, 0),
    (7, 1, 3, 2),
    (7, 1, 3, 6),
    (11, 1, 2, 5),
    (11, 1, 2, 6),
    (11, 1, 3, 5),
    (11, 1, 3, 7),
    (11, 1, 3, 8),
    (13, 1, 3, 9),
    (13, 1, 4, 6),
    (9, 1, 3, 6),
}


def shifts(n):
    yield from range(1, min(10, n))
    r = random.Random(256)
    for _ in range(64):
        yield r.randrange(1, n)


def make(n, a, b, c):
    if n <= 151 and circ(n, a, b) is None:
        result = witness(n, a, b, c)
        assert isinstance(result, tuple), (n, a, b, c, result)
        t, z = result
        return t, "D", bytes(z).hex()
    result = find(n, a, b, c, shifts(n))
    if isinstance(result, str):
        result = find(n, a, b, c, range(1, n), tries=3, seed=256)
    assert isinstance(result, tuple), (n, a, b, c, result)
    t, z = result
    return t, "S", bytes(z[j] for j in sorted(z)).hex()


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    output = Path("build")
    output.mkdir(exist_ok=True)
    with (
        (output / "sites.csv.gz").open("wb") as fp,
        GzipFile(filename="", fileobj=fp, mode="wb", mtime=0) as out,
    ):
        out.write(b"index,a,b,c,h,mode,powers\n")
        for kind in range(1, 4):
            total = dense = 0
            for args in jobs(kind):
                if args in EXCEPT:
                    continue
                h, mode, powers = make(*args)
                dense += int(mode == "D")
                total += 1
                out.write(
                    (",".join(map(str, (*args, h, mode, powers))) + "\n").encode()
                )
            print(
                f"Group {kind} has {total} rows including {dense} dense tests.",
                flush=True,
            )


if __name__ == "__main__":
    main()
