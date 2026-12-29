"""Check the two-layer connections in Babb and Gemini's Welch splitting."""
import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, isqrt
from pathlib import Path
from subprocess import check_output
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

REV = "f81c15e6f50dc99bde22a5cd4e76eb1f2ff35c2e"
FILE = "inquiries/babb-gemini/quartic-welch-split/bridges.csv.gz"
HASH = "ebe52c1df28164753a331d564a0f8aa4110d17da7847c73f37fb3d16a2cc26eb"
ORDER = 8191
assert all(ORDER % j for j in range(2, isqrt(ORDER)+1))
exp, log = [], [-1]*8192
x = 1
for i in range(ORDER):
    assert x and log[x] == -1
    log[x] = i
    exp.append(x)
    x = (x << 1) ^ (0x201b if x >> 12 else 0)
assert x == 1


def mul(a, b):
    return exp[(log[a]+log[b]) % ORDER] if a and b else 0


def div(a, b):
    assert b
    return exp[(log[a]-log[b]) % ORDER] if a else 0


def full_rank(vectors):
    """In characteristic 8191, for the character lattice of the base torus."""
    pivots = {}
    for vec in vectors:
        row = dict(vec)
        while row:
            i = min(row)
            if i not in pivots:
                a = pow(row[i], -1, ORDER)
                pivots[i] = {j: c*a % ORDER for j, c in row.items()}
                break
            a = row[i]
            for j, b in pivots[i].items():
                c = (row.get(j, 0) - a*b) % ORDER
                if c:
                    row[j] = c
                else:
                    row.pop(j, None)
        else:
            raise AssertionError("Dependent characters")


def canon(p, s):
    return min(tuple(sorted(x*pow(y, -1, p) % p for x in s)) for y in s if y)


def record(p, seed, edits):
    z = []
    for i in range(2*p):
        seed = (1664525*seed + 1013904223) & 0xffffffff
        z.append(1 + (seed >> 8) % 8190)
    for pair in edits.split():
        i, a = map(int, pair.split(':'))
        assert 0 <= i < 2*p and 0 < a < ORDER
        z[i] = a
    return z


class Sites:
    def __init__(self, p, s):
        self.p, self.s = p, s
        self.e = [2]*p + [1]*p
        self.nb = [[(p if i < p else 0) + (i+x) % p for x in s]
                   for i in range(2*p)]
        self.prev = [[(p if i < p else 0) + (i-x) % p for x in s]
                     for i in range(2*p)]
        self.I = self.prev[p]

    def mono(self, i, j):
        v = {u: self.e[i] for u in self.nb[i]}
        v[i] = 1
        del v[j]
        return v

    def conditions(self, z, r, k):
        """Check exclusive rows and rank, retaining slot multiplicities."""
        p = self.p
        a, b = {p, *self.I}, {r, *self.prev[r]}
        assert len(a & b) == k
        vectors = []
        for i in a ^ b:
            v = self.mono(i, p if i in a else r)
            assert not {p, r}.intersection(v)
            assert sum(z[j]*e for j, e in v.items()) % ORDER == 0
            vectors.append(v)
        if k == 2:
            assert a & b == {p, r}
            for i, j in ((p, r), (r, p)):
                v = {u: 1 for u in self.nb[i] if u != j}
                assert len(v) == 2 and sum(z[u] for u in v) % ORDER
                vectors.append(v)
        if k:
            assert len(vectors) == 6
            full_rank(vectors)

    def path(self, z, sums, r):
        """Reverse breadth first search. Accumulate *all* shortest signals."""
        p = self.p
        reached = {p, *self.I}
        wave = dict(zip(self.I, (2, 4, 16)))
        for depth in range(1, 2*p+1):
            new = {}
            for j, hj in wave.items():
                for i in self.prev[j]:
                    if i in reached:
                        continue
                    e = self.e[i]
                    d = exp[(z[i] + e*(sums[i]-z[j])) % ORDER] ^ 1
                    a = hj if e == 1 else mul(hj, hj)
                    new[i] = new.get(i, 0) ^ mul(a, d)
            if r in new:
                assert new[r], ("cancelled", self.s, r, depth)
                if r < p:
                    # A closed walk of even length l requires 0 in l*S.
                    assert not depth % 2
                    bits = 1
                    for step in range(1, depth):
                        a, b, c = (bits << j for j in self.s)
                        high = a | b | c
                        bits = (high & ((1 << p)-1)) | (high >> p)
                        assert step % 2 or not bits & 1
                else:
                    assert depth % 2
                return depth, new[r]
            wave = {i: div(a, 1 ^ exp[self.e[i]*sums[i] % ORDER])
                    for i, a in new.items()}
            reached.update(wave)
        raise AssertionError("No path")

    def endpoint(self, z, r=None):
        p = self.p
        sums = [(z[a]+z[b]+z[c]) % ORDER for a, b, c in self.nb]
        assert {i for i, v in enumerate(sums) if not v} == (
            {p} if r is None else {p, r})
        for i in self.I:
            assert (z[i] + 2*(sums[i]-z[p])) % ORDER == 0
        free = set(self.s).difference(self.I)
        if r is None:
            if not free:
                # The last Jacobian coefficients multiplied by w Z_i.
                assert any((exp[z[i]] ^ exp[2*z[p] % ORDER] ^
                            mul(2, exp[z[i]] ^ exp[z[p]])) for i in self.I)
            return 0, 0
        assert free - {r}
        if r < p:
            assert r not in self.I
        else:
            assert self.s[0] == 0 and (r-p) not in {
                (u-v) % p for u in self.s for v in self.s}
            assert r-p not in set(self.I) | set(self.s)
        return self.path(z, sums, r)

    def rotate(self, z, t, swap):
        p = self.p
        x = z[t:p]+z[:t]
        y = z[p+t:]+z[p:p+t]
        return [2*u % ORDER for u in y]+x if swap else x+y


def run(data):
    assert hashlib.sha256(data).hexdigest() == HASH
    rows = csv.reader(gzip.decompress(data).decode("ascii").splitlines())
    assert next(rows) == "p,a,b,c,type,t,seed,replace".split(',')
    result, depth_hist, seen = Counter(), Counter(), defaultdict(dict)
    samples = {}
    for row in rows:
        p, a, b, c, kind, t, seed, edits = row
        p, t, seed = map(int, (p, t, seed))
        s = tuple(map(int, (a, b, c)))
        assert 0 <= s[0] < s[1] < s[2] < p and 0 <= t < p
        g = Sites(p, s)
        z = record(p, seed, edits)
        same = kind == 'YY'
        r = t+p if same else t
        assert t or kind == 'B'
        k = {'H': 1, 'O': 1, 'B': 2, 'D': 0, 'YY': 0}[kind]
        g.conditions(z, r, k)
        if k == 1:
            assert (t in s) == (kind == 'H')
        orientations = [(z, r if kind in ('D', 'H', 'YY') else None)]
        if not k:
            orientations.append((g.rotate(z, t, not same), (p if same else 0)+(-t) % p))
        for zs, site in orientations:
            d, delta = g.endpoint(zs, site)
            depth_hist[d] += 1
            if d <= 8:
                samples.setdefault((kind, d), (g, zs, site, d, delta))
        entry = seen[p].setdefault(canon(p, s), [])
        assert not entry or entry[0][0] == s
        entry.append((s, kind, t))
    assert set(seen) == {p for p in range(5, 152) if all(
        p % i for i in range(2, isqrt(p)+1))}
    for p, groups in seen.items():
        canonical = {canon(p, (1, a, b)) for a, b in combinations(
            [i for i in range(p) if i != 1], 2)}
        assert set(groups) == canonical
        for bundle in groups.values():
            tags = sorted((k, t) for s, k, t in bundle)
            name = ''.join(k for k, t in tags)
            if name == 'D':
                assert tags[0][1]
            elif name in ('HO', 'BB'):
                assert sum(t for k, t in tags) == p
            else:
                assert name == 'BYY' and tags[0][1] == 0 and tags[1][1]
            result[name] += 1
    assert result == dict(D=36842, HO=30, BB=1194, BYY=1000)
    assert sum(depth_hist.values()) == 79132 and max(depth_hist) == 73
    print("Scaling classes", sum(result.values()), dict(result))
    print("Endpoints", sum(depth_hist.values()), "axis", depth_hist[0],
          "longest path", max(depth_hist))
    return samples


def jet_functions(n):
    """Univariate jets over GF(8192), stored from the constant term up."""
    def add(*args):
        out = [0]*(n+1)
        for z in args:
            for i, x in enumerate(z):
                out[i] ^= x
        return out

    def times(*args):
        z = args[0]
        for w in args[1:]:
            out = [0]*(n+1)
            for i, a in enumerate(z):
                if a:
                    for j, b in enumerate(w[:n+1-i]):
                        out[i+j] ^= mul(a, b)
            z = out
        return z
    return add, times


def evaluate(g, coords, n, omitted):
    """Use the actual chart rows, including central W and the switched u."""
    p = g.p
    z = [c[:n+1] for c in coords[:2*p]]
    w = [c[:n+1] for c in coords[2*p:]]
    one = [1]+[0]*n
    add, times = jet_functions(n)
    out = []
    for i, nb in enumerate(g.nb):
        f = times(*(z[j] for j in nb))
        a = times(*(add(one, w[j]) for j in nb))
        b = times(*(add(z[j], w[j]) for j in nb))
        if i == omitted:
            u = add(a, b)
        if g.e[i] == 2:
            f, a, b = (times(y, y) for y in (f, a, b))
        out.append(add(one, times(z[i], f), times(add(one, w[i]), a),
                       times(add(z[i], w[i]), b)))
    if omitted is not None:
        out.append(u)
    return out


def gauss(matrix, colcount):
    """Reduce in place and record operations for successive lifts."""
    operations = []
    for j in range(colcount):
        r = len(operations)
        row = next((i for i in range(r, len(matrix)) if matrix[i][j]), None)
        if row is None:
            continue
        matrix[row], matrix[r] = matrix[r], matrix[row]
        a = matrix[r][j]
        matrix[r] = [div(x, a) for x in matrix[r]]
        updates = []
        for i, vec in enumerate(matrix):
            if i != r and vec[j]:
                b = vec[j]
                updates.append((i, b))
                matrix[i] = [x ^ mul(b, y) for x, y in zip(vec, matrix[r])]
        operations.append((row, a, updates))
    assert len(operations) == len(matrix)

    def solve(rhs):
        for r, (row, a, updates) in enumerate(operations):
            rhs[row], rhs[r] = rhs[r], rhs[row]
            rhs[r] = div(rhs[r], a)
            for i, b in updates:
                rhs[i] ^= mul(b, rhs[r])
        return rhs
    return solve


def lift(g, z, site, depth, delta):
    """Eliminate by coefficient lifting, without using path formulas."""
    p = g.p
    degree = 1 << (depth//2)
    coords = [[exp[a]] + [0]*degree for a in z] + [[0]*(1+degree) for i in z]
    coords[3*p][0] = 2
    if site is None:
        variables = list(range(4*p))
    else:
        free = set(g.s) - set(g.I) - {site}
        h = min(free)
        other = g.nb[site][0] if site < p else site-p
        variables = [*g.I, h, other] + [
            2*p+i for i in range(2*p) if i not in {p, site, *g.I}]
        assert len(variables) == len(set(variables)) == 2*p
    rows = [i for i in range(2*p + int(site is not None)) if i != site]
    columns = []
    for j in variables:
        coords[j][1] = 1
        raw = evaluate(g, coords, 1, site)
        assert all(not f[0] for f in raw)
        columns.append([raw[i][1] for i in rows])
        coords[j][1] = 0
    solve = gauss(list(map(list, zip(*columns))), len(variables))
    if site is None:
        return
    for i, a in zip(g.I, (2, 4, 16)):
        coords[2*p+i][1] = a
    # Use v=u=0 and vary the three free differences on one line.
    for k in range(1, degree+1):
        coeff = evaluate(g, coords, k, site)
        for j, a in zip(variables, solve([coeff[i][k] for i in rows])):
            coords[j][k] = a
    full = evaluate(g, coords, degree, site)
    assert not any(any(full[i]) for i in rows)
    assert full[site] == [0]*degree + [delta]


def estimate():
    # Compare the Wan--Zhang numerator with its positive shifted series.
    checks = 0
    for p in range(5, 152, 2):
        if any(p % j == 0 for j in range(2, isqrt(p)+1)):
            continue
        d, r = 2*p, 6*p
        c, h = [1], [1]
        product = 2**d * 3**(2*d)
        partial = shifted = previous = 0
        for j in range(d+1):
            if j:
                # Logarithmic derivatives of (1-2t)^(-d)(1-3t)^(-2d)
                # and (1-t)^(-d)(1-2t)^(-2d) give these recurrences.
                for seq, a, b in ((c, 2, 3), (h, 1, 2)):
                    q = ((a+2*b)*d+(a+b)*(j-1))*seq[-1]
                    if j > 1:
                        q -= a*b*(r+j-2)*seq[-2]
                    value, rem = divmod(q, j)
                    assert not rem
                    seq.append(value)
            num = sum((-1)**k * comb(r+j, k) * c[j-k] for k in range(j+1))
            assert num + previous == h[j]
            previous = num
            partial += product*num - ((-1)**j if j else 0)
            if j % 2 == 0:
                shifted += product*h[j]
            checks += 1
        # For even d the correction terms in M sum to zero.
        assert partial == shifted
        assert shifted * 7**d <= 2**(14*p) * 16**d
        assert shifted**2 < 2**(33*p)
    print("Wan-Zhang coefficients", checks)


def main():
    if len(sys.argv) == 2:
        data = Path(sys.argv[1]).read_bytes()
    else:
        data = check_output(["git", "show", REV+":"+FILE],
                            cwd=Path(__file__).resolve().parent)
    samples = run(data)
    for sample in samples.values():
        lift(*sample)
    print("Jacobian and coefficient checks", sorted(samples))
    estimate()


if __name__ == '__main__':
    main()
