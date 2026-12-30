"""Specialization bounds for the signed odd part theorem. Python 3.10+.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from itertools import product
from math import gcd

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def lowbit(x):
    return x & -x


def poly_divmod(a, b):
    """Coefficient lists in low-bit-first order over the two-element field."""
    assert b
    quotient = 0
    while (diff := a.bit_length() - b.bit_length()) >= 0:
        quotient ^= 1 << diff
        a ^= b << diff
    return quotient, a


def poly_gcd(a, b):
    while b:
        a, b = b, poly_divmod(a, b)[1]
    return a


def poly_mul(a, b):
    if a.bit_count() > b.bit_count():
        a, b = b, a
    answer = 0
    while a:
        i = lowbit(a)
        answer ^= b << (i.bit_length()-1)
        a ^= i
    return answer


def rational(ns, vec):
    """Return the reduced rational function prod (1 + w^n)^v."""
    num = den = 1
    for n, v in zip(ns, vec):
        a = abs(v)
        while a:
            k = lowbit(a)*abs(n)
            a ^= lowbit(a)
            if v > 0:
                num ^= num << k
            else:
                den ^= den << k
        if n < 0:
            num <<= max(n*v, 0)
            den <<= max(-n*v, 0)
    g = poly_gcd(num, den)
    return poly_divmod(num, g)[0], poly_divmod(den, g)[0]


def minimal_polynomial(f, mod):
    """Minimal polynomial of f(t), where mod(t) = 0. Skip poles."""
    def red(a):
        return poly_divmod(a, mod)[1]

    a, b = map(red, f)
    if not b:
        return 0
    value = next(v for v in range(1 << (mod.bit_length()-1)) if red(poly_mul(v, b)) == a)
    powers = [1]
    masks = {0: 0, 1: 1}
    while True:
        p = red(poly_mul(powers[-1], value))
        bit = 1 << len(powers)
        if p in masks:
            return bit | masks[p]
        masks.update({x ^ p: mask | bit for x, mask in masks.items()})
        powers.append(p)


def lift(f, minpoly):
    """Clear denominators in minpoly(f(Y))."""
    n, d = f
    value = denpow = 1
    for i in range(minpoly.bit_length()-2, -1, -1):
        value = poly_mul(value, n)
        denpow = poly_mul(denpow, d)
        if (minpoly >> i) & 1:
            value ^= denpow
    return value


def irreducible(mod):
    n = mod.bit_length()-1
    if n < 2:
        return False
    v = 2
    for _ in range(n//2):
        v = poly_divmod(poly_mul(v, v), mod)[1]
        if poly_gcd(mod, v ^ 2) != 1:
            return False
    return True


MODS = [i for i in range(8, 256) if irreducible(i)]


def verify_upper_bound(f, g, degree):
    """Test deg gcd(H_f,H_g) = k * degree for a finite specialization."""
    best = None
    for mod in MODS:
        k = mod.bit_length()-1
        p, q = minimal_polynomial(f, mod), minimal_polynomial(g, mod)
        if min(p.bit_length(), q.bit_length()) != k+1:
            continue
        total = poly_gcd(lift(f, p), lift(g, q)).bit_length()-1
        best = total/k if best is None else min(best, total/k)
        assert total >= k*degree, (mod, total, degree)
        if total == k*degree:
            return k
    raise AssertionError((best, degree))


def shape(a,b,c,d):
    A, C, E, D = a*a-2*b*b, c*c-2*d*d, a*c-2*b*d, a*d-b*c
    if gcd(A,C,E,D) != 1 or not D or E in (A,C):
        return
    h = gcd(a-c, 2*(b-d))
    n = ((A-E)//h, (E-C)//h, 2*D//h)
    v = ((c, 2*d), (-a, -2*b), (d-b, c-a))
    t = tuple(map(lowbit, n))
    m = tuple(a//b for a,b in zip(n,t))
    if len(set(m)) != 3:
        return
    e = lowbit(gcd(*(x*y for x,row in zip(t,v) for y in row)))
    return n, v, m, e


def power_bits(x):
    return x.bit_length()-1 if x == lowbit(x) and x > 0 else 0


def predicted(m, v):
    if min(m) < 0 < max(m):
        return 'mixed', 1
    a, b, c = sorted(map(abs, m))
    r, rem = divmod(1 + lowbit(b-a), a)
    if not rem:
        bits = [power_bits(x*r-1) for x in (a,b,c)]
        g = gcd(*bits)
        if all(bits) and g > 1:
            return 'scaled', 1 + r*((1 << (g-1))-1)
    if a == 1:
        j, k = power_bits(b-1), power_bits(c-1)
        g = gcd(j,k)
        if min(j,k) and g > 1:
            comp = v[next(i for i,x in enumerate(m) if abs(x)==1)]
            s = gcd((1 << g)-1, *comp) if (j//g)%2 and (k//g)%2 else 1
            return 'affine', s << (g-1)
    return 'same sign', 1


def check_case(data):
    n, v, m, e = data
    category, count = predicted(m,v)
    f, g = [rational(n, row) for row in zip(*v)]
    k = verify_upper_bound(f, g, 2*count*e)
    return category, count, k


SAMPLES = [
    ((17,1,17,5), 2),          # affine, trivial scalar
    ((5,1,65,1), 6),           # affine, scalar of order three
    ((65,9,65,1), 4),          # affine, translation field of order eight
    ((205,1,205,13), 6),       # scaled with an odd part of one, r = 5
    ((65,5,65,17), 2),         # scaled, r = 1
    ((9,-1,-27,71), 2),        # first example of goldexception.tex
    ((1,5,1,-5), 1),           # opposite signs with matching magnitudes
    ((-3,1,-3,-1), 1),         # both signed units
]


def run(radius=7):
    for p, expected in SAMPLES:
        data = shape(*p)
        category, count, k = check_case(data)
        assert count == expected
        print(f'{p}  m={data[2]}  {category}  pairs={count}  k={k}')
    distinct = {}
    for a,b,c,d in product(range(1,radius+1,2), range(-radius,radius+1),
                           range(1,radius+1,2), range(-radius,radius+1)):
        data = shape(a,b,c,d)
        if data:
            n = data[0]
            key = n if n[0]>0 else tuple(-x for x in n)
            distinct.setdefault(key, data)
    tally = Counter()
    for key, data in sorted(distinct.items()):
        try:
            category, count, k = check_case(data)
        except AssertionError:
            print('Failure on', key, data)
            raise
        tally[category, count] += 1
    print('Radius',radius,'distinct normalized triples', sum(tally.values()))
    for (category,count), total in sorted(tally.items()):
        print(category,'pairs',count,'cases',total)


if __name__ == '__main__':
    run()
