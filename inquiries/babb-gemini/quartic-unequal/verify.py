#!/usr/bin/env python3
"""Independent exact checks for unequal.tex and its quadratic certificates."""

import csv
from fractions import Fraction
from functools import cache
from math import comb, gcd
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run the verifier with assertions enabled.")


def rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def pgcd(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def product(a, b, f):
    ab = 0
    while b:
        low = b & -b
        ab ^= a << (low.bit_length() - 1)
        b ^= low
    return rem(ab, f)


@cache
def field(h, tail):
    assert 1 <= tail < 1 << h and tail % 2
    f = (1 << h) + tail
    x = 2
    for i in range(1, h+1):
        x = product(x, x, f)
        if i <= h//2:
            # Any reducible polynomial has some factor of degree <= h/2.
            assert pgcd(f, x ^ 2) == 1
    assert x == 2
    # Evaluate the linear Frobenius operator a byte at a time.
    table = []
    for i in range(0, h, 8):
        row = [0]
        for j in range(8):
            t = rem(1 << (2*(i+j)), f)
            row += [a ^ t for a in row]
        table.append(row)

    def sq(x):
        z = 0
        for row in table:
            z ^= row[x & 255]
            x >>= 8
        assert not x
        return z

    return f, sq


def check_collision(h, s, tail, t, u):
    f, sq = field(h, tail)
    assert 1 < t < 1 << h and 0 < u < 1 << h
    # A 2-power of Z+a in Z^2+Z=u has the form Z+b.
    def frob(a, j):
        for _ in range(j):
            a = sq(a) ^ u
        return a

    assert frob(0, h) == 1  # Tr(u)=1, hence the algebra is a field.

    def P(a):
        # Directly multiply the five factors (Z+a)^3 (Z+a+1)
        # (Z+a+1)^(2^s), using (x,y) for x+y Z.
        b = frob(a ^ 1, s)
        x, y = 1, 0
        for c in [a, a, a, a ^ 1, b]:
            x, y = product(x, c, f) ^ product(y, u, f), x ^ product(y, c ^ 1, f)
        return x, y

    points = [P(a) for a in [0, 1, t, t ^ 1]]
    for x, y, z, v in zip(*points):
        assert x ^ y ^ z ^ v == 0


def certificates():
    def excluded(h, s):
        if h % 2 and s in (h, 2*h-1):
            return True
        if h % 2 == 0 and s == h+1:
            return True
        return (h, s) == (4, 3)

    expected = [(h, s) for h in range(2, 136) for s in range(1, 2*h, 2)
                if 4*s > h and not excluded(h, s)]
    assert len(expected) == 7821
    with Path(__file__).with_name('witnesses.csv').open(encoding='ascii', newline='') as f:
        rows = csv.reader(f)
        assert next(rows) == ['h', 's', 'tail', 't', 'u']
        for h, s in expected:
            i, j, b, t, u = next(rows)
            assert (int(i), int(j)) == (h, s)
            check_collision(h, s, int(b, 16), int(t, 16), int(u, 16))
        assert next(rows, None) is None
    assert field.cache_info().currsize == 134
    print("Verified 7,821 conjugate collisions directly in the quadratic extensions.")


def exceptional(r, s):
    assert 1 <= r < s
    ans = {}
    if r == 1:
        ans[-s] = 1 + (1 << (s+2))
        if s >= 3:
            ans[0] = 1 + (1 << (s-2))
    if (r, s) == (1, 2):
        ans[1] = 13
    if (r, s) == (3, 4):
        ans[0] = 13
    if (r, s) in [(1, 3), (2, 4), (1, 5)]:
        ans[-4 if s == 3 else -3] = 57
    return ans


def check_shifts():
    families = {1 + (1 << i) for i in range(1, 160)} | {13, 57}
    cases = 0
    for s in range(2, 65):
        C = 10 + 5*s
        for r in range(1, s):
            m, v = (1 << r)+1, (1 << s)+1
            if v*v % m == m*m % v == 0:
                assert (m, v) == (3, 9)
            ex = exceptional(r, s)
            assert len(ex) <= 3
            for c in range(-s-5, s+6):
                d = (m << max(-c, 0)) + (v << max(c, 0))
                odd = d // (d & -d)
                assert (odd in families) == (c in ex)
                assert odd == ex.get(c, odd)
                h = C + 5*abs(c)+1
                q = 1 << h
                assert q > 16*d**4
                D = odd-3
                if odd > 1 and c not in ex:
                    assert q+1 > 3*D and (q+1-3*D)**2 > q*((D-1)*(D-2))**2
                cases += 1
            for c in ex:
                a, b, j = (s, r, -c) if c < 0 else (r, s, c)
                B = max(a, b+j)
                assert B <= s+2 and 5*(10+5*B) <= 7*C
                assert 5*j < C
                if j and a == 1:
                    assert (a, b, j) == (1, 2, 1)
                elif j:
                    assert 2*j > a >= 2
                    M, V = 1 << a, (1 << b)+1
                    H = (1 << (2*j))//M
                    assert H % 2 == 0 and H*V**2 != M
                    assert (H*V**2 - M - 1) % 2 == 1
                elif (a-b) % 2 == 0:
                    assert a == 1 and b % 2 and b >= 3
        assert 6*C > 10*(s+1)
    print("Checked", cases, "integer shifts, Hasse-Weil thresholds and order-two cases.")


def check_orders():
    count = 0
    for d in range(6, 501):
        assert Fraction(1, 6) + Fraction(5, d) <= 1
        for j in range(1, d//2+1):
            if gcd(j, d) > 1:
                continue
            if d <= 10:
                assert j <= 5
            else:
                assert 2*(d+j) <= 3*d
                assert Fraction(1, 2) + Fraction(5, d) < 1
                assert len({0, Fraction(1, j), Fraction(1, d+j), Fraction(-1, d-j)}) == 4
            count += 1
    for n in range(3, 145):
        for l in range(1, 32):
            for t in range(n):
                k, a = divmod(l*t, n)
                g = gcd(k, l, a)
                ell, b, u = l//g, a//g, k//g
                h = gcd(ell, b)
                assert n % h == 0 and gcd(h, u) == 1
                assert (t*(ell//h)-b//h) % (n//h) == 0
                assert gcd(ell//h, b//h) == 1
    print("Checked", count, "order inequalities and the subfield gcd reduction.")


def betti(d, b, a):
    u = b*d + a
    # Raw expansion of (1-2z)^(-2u) (1-3z)^(-d) versus Newton sums
    # for the shifted symmetric functions at 2u ones and d twos.
    shifted, raw, total = [1], [], 0
    degree = 4**u * 3**d
    for i in range(d+1):
        raw.append(sum(comb(2*u+j-1, j) * (1 << j) * comb(d+i-j-1, i-j)
                       * 3**(i-j) for j in range(i+1)))
        if i:
            num = sum((2*u + d*(1 << j))*shifted[i-j] for j in range(1, i+1))
            assert num % i == 0
            shifted.append(num//i)
        coeff = sum((-1)**j * comb(2*u+d+i, j)*raw[i-j] for j in range(i+1))
        assert coeff == sum((-1)**j * shifted[i-j] for j in range(i+1))
        total += degree*coeff - (i != 0)*(-1)**i
    assert total == d % 2 + degree*sum(shifted[d::-2])
    upper = Fraction(200, 7)**d * Fraction(1600, 289)**u
    assert total-3 < upper and upper**2 < 2**((10+5*b)*d + 5*a)


def thresholds():
    lists = 0
    for d in range(2, 19):
        for a in (0, 1, 3, 8, 17):
            for b in range(2, 17):
                betti(d, b, a)
                lists += 1
    for a in range(1, 257):
        for d, h in ((1 << (a-1), 4*a), ((1 << (a+1))-1, 4*a+8)):
            root = 1 << (h//2)
            assert root >= 4*d*d and root**2+1 > (2*d-1)*(2*d-2)*root+6*d
    assert 4*32+8 == 136
    print("Checked every coefficient in", lists, "Betti bounds and both trace thresholds.")


def trace_tests():
    # Formal additive dual. A pair (i,j) denotes D^(2^i) X^(2^j).
    for a in range(2, 129):
        P = {(i, j) for j in range(a) for i in range(j+1)}
        diff = P ^ {(i+1, j+1) for i, j in P}
        assert diff == {(0, j) for j in range(a)} | {(i, a) for i in range(1, a+1)}
    count = 0
    for h, tail in enumerate([3, 3, 3, 5, 3, 3, 27, 3, 9, 5, 9], start=2):
        f, sq = field(h, tail)
        images = {s: set() for s in range(1, 2*h, 2)}
        for x in range(1 << h):
            powers = [x]
            tr = [0]
            for _ in range(2*h):
                tr.append(tr[-1] ^ powers[-1])
                powers.append(sq(powers[-1]))
            if not tr[h]:
                continue
            assert tr[h] == 1
            for s in images:
                y = product(x, tr[s] ^ x, f)
                images[s].add(y)
                a = min(s, abs(s-h), 2*h-s)
                for eps in [0, 1]:
                    if a and s == eps*h+a:
                        assert y == product(x, tr[a] ^ x ^ eps, f)
                    if a and s == (2-eps)*h-a:
                        z = y
                        for _ in range(a):
                            z = sq(z)
                        assert z == product(powers[a], tr[a+1] ^ eps, f)
                count += 1
        good = {s for s in images if len(images[s]) == 1 << (h-1)}
        expected = {h, 2*h-1} if h % 2 else {h+1}
        if h == 4:
            expected.add(3)
        assert good == expected
    print("Verified additive dual identities and", count, "small-field trace evaluations.")


if __name__ == '__main__':
    certificates()
    check_shifts()
    check_orders()
    thresholds()
    trace_tests()
