"""Optional deterministic generator for 88 grid certificates.

Read the output of small.cpp on standard input.  All relative polynomials
are coefficient lists in ascending order, with [] for zero.  During each
search field(H) selects the coefficient field of binary degree H.
"""

import csv
import sys
from functools import cache

tails = {1: 1, 3: 3, 5: 5, 9: 3, 15: 3, 25: 9, 27: 39, 45: 27, 75: 75, 81: 17, 125: 175}


def field(H):
    global h, Q, mul, poly, tail, inv
    h = H
    tail = tails.get(h)
    Q = 1 << h
    poly = Q + tail

    def m(a, b, h=h, Q=Q, poly=poly):
        x = 0
        while b:
            w = b & -b
            x ^= a << (w.bit_length() - 1)
            b ^= w
        while x >= Q:
            x ^= poly << (x.bit_length() - 1 - h)
        return x

    mul = m
    if h <= 11:
        T = [[m(a, b) for b in range(Q)] for a in range(Q)]
        mul = lambda a, b: T[a][b]

    @cache
    def inverse(x):
        assert x
        z = 1
        for i in range(h - 1):
            z = mul(x, mul(z, z))
        return mul(z, z)

    inv = inverse


def mon(p, a):
    return norm([mul(x, a) for x in p])


def norm(L):
    while L and not L[-1]:
        L.pop()
    return L


def add(p, q):
    if len(q) > len(p):
        p, q = q, p
    r = list(p)
    for i, y in enumerate(q):
        r[i] ^= y
    return norm(r)


def prod(p, q):
    if not p or not q:
        return []
    r = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if not x:
            continue
        for j, y in enumerate(q):
            if y:
                r[i + j] ^= mul(x, y)
    return norm(r)


def sq(p):
    r = [0] * (2 * len(p))
    for i, x in enumerate(p):
        r[2 * i] = mul(x, x)
    return norm(r)


def monic(p):
    return mon(p, inv(p[-1])) if p else []


def mod(p, q):
    assert q[-1] == 1
    p = list(p)
    while len(p) >= len(q):
        v = p[-1]
        j = len(p) - len(q)
        for i, x in enumerate(q):
            if x:
                p[j + i] ^= mul(x, v)
        norm(p)
    return p


def gcd(p, q):
    p = monic(p)
    while q:
        q = monic(q)
        p, q = q, mod(p, q)
    return p


def frob(p, k, f):
    for i in range(k):
        p = mod(sq(p), f)
    return p


X = [0, 1]


def irreducible(f):
    n = len(f) - 1
    t = frob(X, h, f)
    if t == X:
        return False
    return frob(t, h * (n - 1), f) == X and gcd(add(t, X), f) == [1]


def make(q):
    for j in range(1, q):
        for t in range(1, min(64, Q)):
            f = [t] + [0] * (q - 1) + [1]
            f[j] = 1
            if irreducible(f):
                return f
    raise ValueError


def solve(columns, b=0):
    piv = [None] * len(columns)
    null = []
    for i, w in enumerate(columns):
        u = 1 << i
        while w:
            j = w.bit_length() - 1
            if not piv[j]:
                piv[j] = w, u
                break
            x, t = piv[j]
            w ^= x
            u ^= t
        if not w:
            null.append(u)
    x = 0
    while b:
        j = b.bit_length() - 1
        if not piv[j]:
            return None, null
        y, t = piv[j]
        x ^= t
        b ^= y
    return x, null


def span(K):
    L = [0]
    for v in K:
        L.extend([x ^ v for x in L])
    return L


class Subfield:
    def __init__(self, q):
        self.q = q
        f = self.f = make(q)
        self.bases = []
        self.sq = []
        self.four = []
        self.maps = [[] for _ in range(q)]
        for i in range(q):
            R = [0] * i + [1]
            v = R
            M = []
            for j in range(q):
                M.append(v)
                v = frob(v, h, f)
            for r in range(h):
                a = mon(R, 1 << r)
                self.bases.append(a)
                self.sq.append(mod(sq(a), f))
                self.four.append(mod(sq(self.sq[-1]), f))
                for j in range(q):
                    self.maps[j].append(mon(M[j], 1 << r))

    def pack(self, p):
        return sum(a << (i * h) for i, a in enumerate(p))

    def unpack(self, x):
        return norm([(x >> (i * h)) & (Q - 1) for i in range(self.q)])

    def multiply(self, p, q):
        return mod(prod(p, q), self.f)

    def find(self, exps, B, d):
        # z^4+tau z= B(z+tau z)
        m = self.maps
        f = self.f
        mm = self.multiply
        out = {}
        for j in exps:
            cols = [
                self.pack(add(t, add(c, mon(add(a, c), B))))
                for t, c, a in zip(self.four, m[j], self.bases)
            ]
            kernel = solve(cols)[1]
            if len(kernel) == 1:
                continue
            for z in span(kernel):
                if z < 2 or z & 1:
                    continue
                v = self.unpack(z)
                A = add(v, frob(v, h * j, f))
                if not A:
                    continue
                c = add(v, mm(v, v))
                # A(nu²+nu+1+c+d)=c(nu+tau nu)
                cols = [
                    self.pack(add(mm(A, add(x, y)), mm(c, add(x, t))))
                    for x, y, t in zip(self.bases, self.sq, m[j])
                ]
                rhs = self.pack(mm(A, add(c, [d ^ 1])))
                nu = solve(cols, rhs)[0]
                if nu == None:
                    continue
                out[j] = (v, self.unpack(nu))
                break
        return out


def factors(f):
    if not f or len(f) <= 1:
        return
    if len(f) <= 6:
        if len(f) == 6 and irreducible(f):
            yield f
        return
    for r in range(1, 8):
        for i in range(h):
            x = [0] * r + [1 << i]
            tr = []
            for _ in range(5 * h):
                tr = mod(add(sq(tr), x), f)
            a = gcd(f, tr)
            b = gcd(f, add(tr, [1]))
            if len(a) < len(f) and len(b) < len(f):
                yield from factors(a)
                yield from factors(b)
                return
    raise ArithmeticError


def quintic(B, d, iset):
    # T(a)=a+B/(a²+a+d)
    seq = [(X, [1])]
    for i in range(5):
        x, y = seq[-1]
        yy = sq(y)
        den = add(add(sq(x), prod(x, y)), mon(yy, d))
        seq.append((add(prod(x, den), mon(prod(y, yy), B)), prod(y, den)))
    x, y = seq[-1]
    f = monic(add(x, prod(y, X)))
    exp = frob(X, h, f)
    for s in iset:
        x, y = seq[pow(s, -1, 5)]
        g = gcd(add(prod(exp, y), x), f)
        if len(g) > 1:
            # extract square-free part, if needed.
            sep = add(frob(X, 5 * h, g), X)
            g = gcd(g, sep)
            for P in factors(g):
                if (
                    add(frob(X, h * s, P), X)
                    and mod(add(prod(add(frob(X, h * s, P), X), [d, 1, 1]), [B]), P)
                    == []
                ):
                    yield s, P
                    break


def cubic(t):
    # w³+Jw+J=0, w^2+t*w=v, v^2+t*v=w+v
    J = mul(t, t) ^ t ^ 1
    if t in [0, 1]:
        return None
    a, b = 1, 0
    for i in range(h):
        u, v = mul(a, a), mul(b, b)
        a, b = mul(u, t) ^ v, u ^ mul(v, t ^ 1)
    assert (a, b) in [(0, 1), (1, 1), (1, 0)]
    if not b:
        return None
    s = a + 1
    d = mul(t, inv(J))
    f = [J, J, 0, 1]
    return s, d, f


def pack(p):
    return sum(x << (i * h) for i, x in enumerate(p))


def record(rows, p, i, j, f, a, g, b, nu, z):
    # p is the degree of the field containing a. Swap the indices when
    # the degree-five field comes first, so i always denotes the order-3 action.
    key = h, i if p == 3 else j, j if p == 3 else i
    if key not in rows:
        rows[key] = p, tail, *map(pack, [f, a, g, b, nu, z])


def unscaled(H, p, rows):
    field(H)
    q = 15 // p
    R = Subfield(q)

    def missing(i, j):
        return (h, i, j) not in rows if p == 3 else (h, j, i) not in rows

    for it in range(2, min(1200, Q)):
        if p == 3:
            r = cubic(it)
            if r is None:
                continue
            i, d, f = r
            J = [j for j in range(1, q) if missing(i, j)]
            if not J:
                if not any(missing(a, b) for a in [1, 2] for b in range(1, 5)):
                    break
                continue
            for j, (z, nu) in R.find(J, mul(d, d), d).items():
                record(rows, 3, i, j, f, [0, d], R.f, [1], nu, z)
        else:
            for d in (0, 1):
                sol = R.find(range(1, q), it, d)
                I = [i for i in range(1, p) if any(missing(i, j) for j in sol)]
                if I:
                    for i, f in quintic(it, d, I):
                        for j, (z, nu) in sol.items():
                            record(rows, 5, i, j, f, X, R.f, [1], nu, z)


def scaled(H, rows, seeds):
    # Embed the coefficient field in the raw binary field of small.cpp
    # and write raw elements in the cubic basis 1, r, r^2 with r=0b10.
    field(3 * H)
    m = mul
    size = Q
    field(H)

    def mpow(a, k):
        r = 1
        while k:
            if k & 1:
                r = m(r, a)
            a = m(a, a)
            k >>= 1
        return r

    for i in range(2, 10000):
        w = mpow(i, (size - 1) // (Q - 1))
        value = 0
        for k in reversed(range(h + 1)):
            value = m(value, w) ^ (poly >> k & 1)
        if not value:
            break
    assert not value
    col = [m(mpow(w, i), 1 << j) for j in range(3) for i in range(H)]

    def parts(x):
        v, k = solve(col, x)
        assert not k
        return norm([(v >> j * H) % (1 << H) for j in range(3)])

    G = add([0, 0, 0, 1], parts(8))
    assert irreducible(G)
    mm = lambda x, y: mod(prod(x, y), G)
    tt = lambda x: frob(x, 2 * h, G)
    cols = [parts(1 << i) for i in range(3 * h)]
    for hh, Z, b0, K in seeds:
        if hh != H:
            continue
        z, b, k = map(parts, [Z, b0, K])
        assert len(k) == 1
        k = k[0]
        A = add(z, tt(z))
        c = add(z, mm(z, z))
        assert mm(A, add(b, mm(b, b))) == mm(c, add(b, tt(b)))
        assert mon(mm(mm(b, b), mm(b, A)), k) == add(tt(z), frob(z, 2, G))
        co = [pack(add(mm(A, add(x, mm(x, x))), mm(c, add(x, tt(x))))) for x in cols]
        for d in [0, 1]:
            rh = pack(mm(A, add(c, add([1], mon(mm(b, b), d)))))
            nu = solve(co, rh)[0]
            if nu is None:
                continue
            for i, F in quintic(
                k, d, [i for i in range(1, 5) if (h, 2, i) not in rows]
            ):
                record(rows, 5, i, 2, F, X, G, b, parts(nu), z)
        if all((h, 2, i) in rows for i in range(1, 5)):
            break


def main():
    rows = {}
    seeds = []
    for line in sys.stdin:
        data = list(map(int, line.split()))
        if len(data) == 6:
            H, i, j, t, x, y = data
            rows[H, i, j] = 0, t, 15 * H, x, y, 0, 0, 0
        else:
            seeds.append(data)
    # At these six indices a proper subfield gives a linear power.
    for j in range(1, 5):
        rows[5, 1, j] = 0, 3, 3, 0, 2, 0, 0, 0
    for i in (1, 2):
        rows[9, i, 3] = 0, 5, 5, 0, 2, 0, 0, 0
    for H in sorted(tails):
        if H <= 3:
            continue
        unscaled(H, 3, rows)
        if H == 9:
            unscaled(H, 5, rows)
        if H <= 9:
            scaled(H, rows, seeds)
        assert all((H, i, j) in rows for i in [1, 2] for j in range(1, 5))
        print("Covered", H, file=sys.stderr)
    assert len(rows) == 88
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        ["h", "i", "j", "p", "tail", "f_or_m", "a_or_x", "g_or_y", "b", "nu", "z"]
    )
    for key, value in sorted(rows.items()):
        out.writerow(key + value)


if __name__ == "__main__":
    main()
