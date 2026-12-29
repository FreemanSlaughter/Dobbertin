"""Cycle profiles on good fibers. Run with --write to regenerate samples.csv."""
import csv
from collections import Counter
from itertools import product
from math import gcd, lcm
from random import Random

import algebra as al

MOD = {4: 0x13, 5: 0x25, 8: 0x11d, 9: 0x211, 10: 0x409, 14: 0x402b, 16: 0x1002d}


def from_points(perm):
    assert sorted(perm) == list(range(len(perm)))
    ans = Counter()
    used = set()
    for i in perm:
        if i not in used:
            j = i
            k = 0
            while j not in used:
                used.add(j)
                k += 1
                j = perm[j]
            ans[k] += 1
    return ans


def cartesian(x, y):
    z = Counter()
    for i, a in x.items():
        for j, b in y.items():
            z[lcm(i, j)] += a*b*gcd(i, j)
    return z


def twisted_product(x):
    # (u,v) -> (v,T(u)), on two copies of the 18 sheets.
    p = []
    for i, a in x.items():
        for _ in range(a):
            m = len(p)
            p.extend(m+(j+1) % i for j in range(i))
    return from_points([v*len(p)+p[u] for u in range(len(p)) for v in range(len(p))])


def nine(f, args, shift):
    """Induced action on the finite etale algebra. Return None for excluded fibers."""
    add, mul, sc = f.add, f.times, f.scale
    R = [0, 1]
    if len(args) == 2:
        b, c = args
        if b in (0, 1) or c in (0, 1):
            return
        bb = f.mul(b, b)
        p = [f.mul(b, bb), bb, 0, bb ^ c, b, 1, b, 0, 0, 1]
    else:
        if min(args) < 2:
            return
        p = add(f.at(al.A, args[:3]), sc(f.at(al.B, args[:3]), args[3]))
    if len(p) != 10 or f.gcd(p, al.derivative(p)) != [1]:
        return

    def m(x, y):
        return f.div(mul(x, y), p)[1]

    def sq(x):
        return m(x, x)

    def ev(u, v):
        w = []
        for t in reversed(u):
            w = add(m(w, v), [t] if t else [])
        return w

    def inv(v):
        return f.inverse(v, p)

    try:
        if len(args) == 2:
            h = add(add(sq(R), R), add(sc(inv(R), b), [1]))
            step, diff = add(R, h), R
            for z in [h, add(h, add(sq(R), R))]:
                inv(z)
            assert m(step, sq(add(h, [1]))) == [c]
        else:
            for pol in (al.D, al.E, al.U, al.B, al.N, al.L):
                inv(f.at(pol, args[:3]))
            x = m(f.at(al.N, args[:3]), inv(f.at(al.L, args[:3])))
            h = m(add(R, [1]), x)
            v1 = sc(add(R, x), args[0])
            v2 = m(m(x, f.at(al.U, args[:3])), inv(R))
            v = [add(x, v1), v1, v2, add(m(R, x), v2)]
            v += [sq(y) for y in v]
            w = [add(i, j) for i, j in zip(v, v[1:])]
            step, diff = m(w[3], inv(w[1])), v[0]
            for i, ai in enumerate(args):
                den = add(w[i+2], sq(w[i]))
                inv(den)
                assert m(w[i], v[i+1]) == sc(den, ai)
    except ZeroDivisionError:
        return
    if not shift:
        step, diff = R, []
    k = f.n // len(args) if shift else f.n
    # At every step x goes to x+diff. The squaring uses x^2=x+h.
    for _ in range(k):
        step, diff = sq(step), add(h, sq(diff))
    assert not ev(p, step)
    assert ev(h, step) == add(h, add(diff, sq(diff)))
    y, z = R, []
    cycles = Counter()
    for i in range(1, 19):
        y, z = ev(step, y), add(z, ev(diff, y))
        fixed = 2*(len(f.gcd(f.gcd(p, add(y, R)), z))-1)
        rest = fixed - sum(j*a for j, a in cycles.items() if i % j == 0)
        assert rest >= 0 and rest % i == 0
        if rest:
            cycles[i] = rest//i
        if sum(j*a for j, a in cycles.items()) == 18:
            return cycles
    raise AssertionError("not a permutation")


def profiles9():
    for family, ell in [('Welch', 2), ('Welch', 4), ('Niho', 4)]:
        for shift in [False, True]:
            n = 9 if shift else 4
            f = al.Field(n, MOD[n])
            prng = Random(100*ell+n)
            found = 0
            seen = set()
            for _ in range(500):
                if shift:
                    a = prng.randrange(2, f.q)
                    args = [f.power(a, 1 << (i*pow(ell, -1, n) % n)) for i in range(ell)]
                else:
                    args = [prng.randrange(2, f.q) for i in range(ell)]
                if family == 'Welch' and ell == 4:
                    x = nine(f, args[::2], shift)
                    if not x:
                        continue
                    if shift:
                        counts = twisted_product(x)
                    else:
                        y = nine(f, args[1::2], False)
                        if not y:
                            continue
                        counts = cartesian(x, y)
                else:
                    counts = nine(f, args, shift)
                if counts and tuple(args) not in seen:
                    seen.add(tuple(args))
                    assert not shift or counts[1] in (0, 2)
                    yield family, ell, 0, shift, n, args, counts
                    found += 1
                if found == 12:
                    break
            assert found == 12


def at(xs, i, f):
    return f.power(xs[i % len(xs)], 1 << (i//len(xs)))


def translate(xs, n, f):
    return tuple(at(xs, i+n, f) for i in range(len(xs)))


def kasami(ell, j, f):
    """Lists of determinant-one matrices modulo left diagonal action."""
    g = gcd(ell, j)
    t, h = ell//g, j//g
    q = 1 << h
    m = f.mul
    base = [x for x in range(f.q) if f.power(x, q) == x]
    ext = [x for x in range(f.q) if f.power(x, q*q) == x]
    assert len(base) == q and len(ext) == q*q
    if t % 2:
        group = [(a, b, f.power(b, q), f.power(a, q)) for a, b in product(ext, repeat=2)]
    else:
        group = product(base, repeat=4)
    reps = {}
    for a, b, c, d in group:
        if m(a, d) ^ m(b, c) != 1:
            continue
        key = (m(b, f.inv(a)) if a else -1, m(d, f.inv(c)) if c else -1)
        reps[key] = a, b, c, d
    assert len(reps) == q*(q+(-1)**t)
    for init in product(reps.values(), repeat=g):
        v = [None]*ell
        for i, (a, b, c, d) in enumerate(init):
            for k in range(t):
                p = i+k*j
                v[p % ell] = tuple(f.power(z, 1 << ((-(p//ell)) % f.n))
                                   for z in (a, b, c, d))
                a, b, c, d = d, c, b, a
        for i, (a, b, c, d) in enumerate(v):
            assert tuple(f.power(z, 1 << ((i+j)//ell)) for z in v[(i+j) % ell]) == (d, c, b, a)
        yield v


def direct_profiles():
    """Raw inputs fixed or reversed by the indicated power of D."""
    field = al.Field(4, MOD[4])  # Field of the constant label matrices.
    for ell in (3, 4):
        for shift in [False, True]:
            for j in (1, 2):
                n = (7 if (ell,j) == (3,1) else 5) if shift else 8
                k = n if shift else ell*n
                f = al.Field(2*n, MOD[2*n])
                sub = [x for x in range(1, f.q) if f.power(x, 1 << n) == x]
                labels = list(kasami(ell, j, field))
                for rev in (False, True):
                    # A raw sheet v=(x,y) with D^k v = J^rev v.
                    rng = Random(1000*ell+100*n+10*j+int(rev))
                    def make(degree):
                        step = gcd(ell, degree)
                        size = degree//step
                        roots = sub if size == n else range(1, f.q)
                        z = [rng.choice(roots) for _ in range(step)]
                        return tuple(f.power(z[i % step], 1 << ((i//step)*pow(ell//step, -1, size) % size))
                                     for i in range(ell))
                    for _ in range(100):
                        x = make(2*k if rev else k)
                        y = translate(x, k, f) if rev else make(k)
                        assert translate(y, k, f) == (x if rev else y)
                        assert translate(x, k, f) == (y if rev else x)
                        ratios = tuple(f.mul(xi, f.inv(yi)) for xi, yi in zip(x, y))
                        if any(f.power(z, 16) == z for z in ratios):
                            continue
                        if any(f.mul(z, at(ratios, i+j, f)) == 1 for i, z in enumerate(ratios)):
                            continue
                        if all(z != at(ratios, i+2*j, f) for i, z in enumerate(ratios)):
                            break
                    else:
                        raise AssertionError("no regular raw sheet")
                    # Determinant tests make the four adjacent inner products
                    # reconstruct the bases. Excluding F16 ratios keeps EVERY
                    # transformed row nonzero, even over the compositum.
                    def key(v, power, swap):
                        def project(u, w):
                            if swap:
                                u, w = w, u
                            return field.mul(w, field.inv(u)) if u else -1
                        out = []
                        for i in range(ell):
                            a, b, c, d = (field.power(z, 1 << ((i+power)//ell)) for z in v[(i+power) % ell])
                            out.append((project(a, b), project(c, d)))
                        return tuple(out)
                    ix = {key(v, 0, False): i for i, v in enumerate(labels)}
                    assert len(ix) == len(labels)
                    cnt = from_points([ix[key(v, k, rev)] for v in labels])
                    args = x+y
                    yield "Kasami", ell, j, shift, n, args, cnt
                    # For Gold and inverse normalize the same pair to sum 1.
                    # The normalizing ratios all avoid the label field.
                    for family in (["Gold", "Inverse"] if j == 1 else ["Gold"]):
                        if family == "Inverse":
                            kernel = list(product(range(2), repeat=ell))
                        else:
                            constants = [u for u in range(16) if field.power(u, 1 << j) == u]
                            kernel = [z for z in product(constants, repeat=ell)
                                      if translate(z, j, field) == z]
                            assert len(kernel) == 1 << j
                        perm = [kernel.index(tuple(v ^ rev for v in translate(z, k, field))) for z in kernel]
                        yield family, ell, (0 if family == 'Inverse' else j), shift, n, args, from_points(perm)


HEADER = ['family', 'ell', 'j', 'coset', 'n', 'data', 'length:count']


def rows():
    yield HEADER
    for profiles in (direct_profiles, profiles9):
        for fam, ell, j, shift, n, data, cycles in profiles():
            assert not shift or cycles[1] in (0, 2)
            yield [fam, str(ell), str(j), 'Gsigma' if shift else 'G', str(n),
                   ' '.join(map(str, data)), ' '.join(f'{i}:{cycles[i]}' for i in sorted(cycles))]


if __name__ == '__main__':
    import sys
    if sys.argv[1:] != ['--write']:
        raise SystemExit('Use --write to regenerate samples.csv')
    with open('samples.csv', 'w', newline='') as out:
        csv.writer(out, lineterminator='\n').writerows(rows())
