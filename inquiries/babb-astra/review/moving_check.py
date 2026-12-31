"""Referee checks for the general one-moving-bit draft. Pure Python 3.10+."""

from fractions import Fraction as F
from math import comb, gcd

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def multiply(a, b):
    """Multiply binary polynomials in z, represented as bit masks."""
    if a.bit_count() > b.bit_count():
        a, b = b, a
    out = 0
    while a:
        bit = a & -a
        a ^= bit
        out ^= b << (bit.bit_length() - 1)
    return out


def product(*args):
    x = 1
    for y in args:
        x = multiply(x, y)
    return x


def power(x, e):
    y = 1
    while e:
        if e & 1:
            y = multiply(y, x)
        e >>= 1
        if e:
            x = multiply(x, x)
    return y


def h(i):
    return (1 << i) ^ power(3, i)  # z^i + (z+1)^i


def local(m, p):
    """Clear denominators, then compare every coefficient in F2[z,u,t,w]."""
    e = (m-1) & -(m-1)
    cap = e+2 if p == 2 else (2 if m % 4 == 1 else 4)
    # Keys give (u,t,w) exponents. Values are polynomials in z.
    zero = (0, 0, 0)
    one = {zero: 1}
    z = {zero: 2}
    u, t, w = ({i: 1} for i in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))

    def add(*xs):
        out = {}
        for a in xs:
            for k, v in a.items():
                out[k] = out.get(k, 0) ^ v
        return {k: v for k, v in out.items() if v}

    def mul(a, b):
        out = {}
        for (i, j, k), x in a.items():
            for (ii, jj, kk), y in b.items():
                key = (i+ii, j+jj, k+kk)
                if sum(key) <= cap:
                    out[key] = out.get(key, 0) ^ multiply(x, y)
        return {k: v for k, v in out.items() if v}

    def exp(a):
        val = one
        for bit in bin(m)[2:]:
            val = {(2*i, 2*j, 2*k): multiply(x, x)
                   for (i, j, k), x in val.items() if 2*(i+j+k) <= cap}
            if bit == '1':
                val = mul(a, val)
        return val

    def row(a, b):
        return add(mul(exp(a), b), mul(exp(add(a, one)), add(b, one)))

    # With y_i=N/D, solve F_{y_{i+1}}(y_i)=row_i(x) homogeneously.
    x = [z, add(z, u), add(z, w)][:p]
    y0 = add(z, t)
    num, den = y0, one
    for i in range(p-1):
        b = row(x[i], x[i+1])
        g = exp(add(num, den))
        num, den = add(mul(b, exp(den)), g), add(exp(num), g)
    residual = add(mul(row(x[-1], z), exp(den)), mul(y0, exp(num)),
                   mul(add(y0, one), exp(add(num, den))))
    H = h(m)
    assert den[zero] == power(H, 1 if p == 2 else m+1)
    if p == 2:
        # The half residual has no normalization. Clear A and B with H^m.
        k = m-1-e
        a = multiply(power(6, k), power(H, m-1))
        b = a if e > 2 else multiply(power(H, m-2),
            product(h(k), H, H) ^ power(h(k+2), 3))
        assert a and b
        expected = {(e+1, 1, 0): a, (e, 2, 0): b}
    elif m % 4 == 1:
        expected = {(0, 2, 0): multiply(h(m-1), power(H, m*(m+1)))}
    else:
        # The third residual in the draft has an extra division by H.
        scale = power(H, m*(m+1)-2)
        a = product(scale, H, power(6, m-3))
        b = multiply(scale, product(h(m-3), H, H) ^ power(h(m-1), 3))
        c = product(scale, H, H, h(m-3)) if comb(m+1, 4) % 2 else 0
        assert a and b
        expected = {(3, 1, 0): a, (2, 1, 1): a, (0, 1, 3): a,
                    (2, 2, 0): b, (1, 2, 1): b, (0, 2, 2): b}
        if c:
            expected[0, 4, 0] = c
    assert residual == expected, (p, m, len(residual))


def bounds():
    # Independent integer-power checks of the logarithm estimates.
    assert 2**83 < 10**25
    assert 16**5 < 2**6 * 7**5 and 80**80 < 2**83 * 39**80
    assert 2**338 < 26**72 < 2**339
    # Evaluate the limiting ratios at A=83/25 by rational arithmetic.
    for j, c, n_over_a in [(2, 207, 72), (3, 190, 72), (4, 170, 72), (2, 170, 36)]:
        ratio = (F(2)*25/83 + j*(4+F(12, 5)*25/83))/n_over_a + F(83*c, 20000)
        assert ratio < 1
        print(f'j={j} c={c}/1000 multiplier={n_over_a} ratio={ratio}')
    # Compare exact rational endpoints, including the reflected midpoint.
    arcs = [(F(0), F(22, 100)), (F(830, 4000), F(1170, 4000)),
            (F(810, 3000), F(1190, 3000)), (F(793, 2000), F(1207, 2000))]
    assert all(a[1] >= b[0] for a, b in zip(arcs, arcs[1:]))
    assert arcs[-1][1] >= F(1, 2)
    assert all(F(c, 1000) + F(j, 72) < F(24, 100)
               for j, c in [(2, 207), (3, 190), (4, 170)])
    assert F(22, 100) + F(1, 72) < F(24, 100)
    assert F(1, 2)+F(10, 2**38) < 1


def field(n):
    # Verify that multiplication by Z has full period on the quotient ring.
    tail = (0, 0, 3, 3, 3, 5, 3, 3, 29, 17, 9, 5, 83, 27, 1091)[n]
    q = 1 << n
    ex, log = [], [-1]*q
    x = 1
    for i in range(q-1):
        assert x and log[x] < 0
        log[x] = i
        ex.append(x)
        x <<= 1
        if x >= q:
            x ^= q | tail
    assert x == 1 and min(log[1:]) == 0

    def pw(x, d):
        if not x:
            assert d > 0
            return 0
        return ex[d*log[x] % (q-1)]

    def mul(x, y):
        return ex[(log[x]+log[y]) % (q-1)] if x and y else 0

    return pw, mul


def rule(n, t, m):
    if m == 3 and n % 2 and 2*t == n-1:
        return True
    if 9*t <= n:
        d = m + (1 << t)
        d //= d & -d
    elif 9*(n-t) <= n:
        d = 1 + (m << (n-t))
    else:
        return False
    return any(gcd(i, n) == 1 and d in (1+(1 << i), 1+(1 << (2*i))-(1 << i))
               for i in range(1, d.bit_length()))


def small_fields():
    outside, checks, positives = set(), 0, 0
    for n in range(2, 15):
        pw, _ = field(n)
        for m in range(3, 32, 2):
            for t in range(n):
                exponent = m + (1 << t)
                values = {pw(x, exponent) ^ pw(x+1, exponent)
                          for x in range(0, 1 << n, 2)}
                apn = len(values) == 1 << (n-1)
                checks += 1
                if rule(n, t, m):
                    assert apn, (n, t, m)
                    positives += 1
                elif apn:
                    outside.add((n, t, m))
    assert {(4, 2, 5), (9, 3, 5)} <= outside
    print(f'Small fields outside the theorem: {checks} triples, {positives} predicted APN, '
          f'{len(outside)} additional APN')
    print('Extra APN triples (n,t,m) with n=14:', sorted(a for a in outside if a[0] == 14))


def norm_exception():
    count = 0
    for h in range(2, 8):
        q = 1 << h
        pw, mul = field(2*h)
        preimages = {x ^ pw(x, q): x for x in range(q*q)}
        assert len(preimages) == q
        for v in range(1, h):
            r = 1 << v
            d = 1 + r*(q+1)
            for u in preimages:
                den = pw(u, r) ^ u
                if not den:
                    continue
                rhs = mul(pw(u, 2*r) ^ u, pw(den, -1))
                x = preimages[pw(rhs, 1 << (h-v))]
                assert u > 1
                assert pw(x,d) ^ pw(x ^ 1,d) == pw(x ^ u,d) ^ pw(x ^ u ^ 1,d)
                count += 1
    print(f'Norm exception: {count} direct collisions for 2 <= h <= 7')


def split_exception():
    # All 32 inputs are more than the degree p+1 in X for these four cases.
    pw, mul = field(5)
    count = 0
    for p in (2, 4, 8, 16):
        def H(x):
            return pw(x, p) ^ x ^ 1

        def row(c, x):
            return pw(x ^ 1, p+1) ^ mul(c, H(x))

        for s in range(32):
            for t in range(32):
                u = s ^ t
                D = pw(u, p) ^ u
                if not D:
                    continue
                d = mul(pw(u, 2*p) ^ u, pw(D, -1))
                lam = mul(H(t), pw(D, -1))
                for X in range(32):
                    Y = mul(row(X, s) ^ pw(t ^ 1, p+1), pw(H(t), -1))
                    C = row(pw(s,p*p), X) ^ row(pw(t,p*p), Y)
                    W = X ^ Y ^ pw(u, p)
                    P = pw(d ^ 1, p) ^ mul(d, pw(W,p-1)) ^ mul(H(lam), pw(W,p))
                    assert C == mul(W, P)
                    count += 1
    print(f'Positive exceptional split: {count} coefficient-identity evaluations in F32')


if __name__ == '__main__':
    bounds()
    for p, hi in [(2, 65), (3, 33)]:
        for m in range(3, hi+1, 2):
            local(m, p)
        print(f'Exact cleared residuals for {p} rows, odd 3 <= m <= {hi}')
    small_fields()
    norm_exception()
    split_exception()
