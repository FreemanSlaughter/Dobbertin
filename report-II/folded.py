"""Binary subfield criterion. Compare with direct derivative pairs in the extension."""
from math import gcd
from universal import field


def folded(m, d, k):
    q = 1 << m
    M = q - 1
    def red(t):
        return 1 + (t - 1) % M if t else 0

    def selected(a, b):
        return ((a | b) == M) and (a != M or b != M)

    p = 0
    mask = k ^ (1 << (k.bit_length() - 1))
    u = mask
    while True:
        v = k ^ u
        p ^= selected(red(d*u), red(d*v))
        e = 1 + (d*(u + q*v) - 1) % (q*q - 1)
        p ^= selected(e % q, e // q)
        if u == 0:
            return p
        u = (u-1) & mask


def check(m):
    q = 1 << m
    M = q*q-1
    mul, power = field(2*m)
    inputs = [x for x in range(0, q*q, 2) if (power(x, q) ^ x) < 2]
    assert len(inputs) == q
    passing = []
    for d in range(1, M+1):
        vals = [power(x, d) ^ power(x+1, d) for x in inputs]
        assert all(power(z, q) == z for z in vals)
        powers = [1]*q
        ok = True
        for k in range(1, q-1):
            p = 0
            for i,z in enumerate(vals):
                powers[i] = mul(powers[i], z)
                p ^= powers[i]
            assert p == folded(m,d,k)
            if p:
                ok = False
        if gcd(d, M) == 3:
            assert ok == (len(set(vals)) == q)
            if ok:
                passing.append(d)
                if m >= 3:
                    assert (d % q | d // q) != q-1
    print('m', m, 'verified', M, 'powers, passes with gcd 3', len(passing))
    if m == 4:
        assert 21 in passing
        assert len({power(x,21)^power(x+1,21) for x in range(0,q*q,2)}) < q*q//2


if __name__ == '__main__':
    for m in range(2,6):
        check(m)
