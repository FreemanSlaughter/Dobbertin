"""Check matched pairs and the three leading coefficients in Section 3.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
if not __debug__:
    raise SystemExit("Enable assertions.")

# T^8 + T^4 + T^3 + T^2 + 1, with primitive T.
exp = [1]
for i in range(255):
    x = exp[-1] << 1
    exp.append(x ^ 285 if x > 255 else x)
assert exp.pop() == 1 and len(set(exp)) == 255 and 0 not in exp
log = {x: i for i, x in enumerate(exp)}


def mul(x, y):
    return exp[(log[x]+log[y]) % 255] if x and y else 0


def div(x, y):
    assert y
    return exp[(log[x]-log[y]) % 255] if x else 0


def power(x, n):
    return exp[n*log[x] % 255] if x else 0


def test(m, T):
    v, rem = divmod(m*T-1, T-1)
    assert not rem and v > m and v % 2
    d = m*T
    match = {}
    first = None
    count = 0
    for b in range(2, 256):
        z = power(b, T)
        for p in range(2, 256):
            if p in (z, b):
                continue
            g1 = div(power(b, v*T+1), power(p, v))
            g2 = div(power(b^1, v*T+1), power(p^1, v))
            if g1 == g2:
                continue
            c = div(1, g1 ^ g2)
            w = power(mul(c, g1), pow(m, -1, 255))
            assert mul(power(w^1, m), power(p^1, v)) == mul(c, power(b^1, v*T+1))
            if w == z:
                continue
            G = div(mul(z, z^1), mul(w^z, p^z))
            E = div(z ^ power(w, d), power(w^z, d))
            F = div(z ^ power(z, T), power(p^z, T))
            e = [div(w^1, w^z), div(w, w^z)]
            f = [div(z^1, p^z), div(z, p^z)]

            def avg(r, a):
                return mul(r, a[0]) ^ mul(r^1, a[1])
            assert avg(w, e) == avg(z, f) == 0
            assert avg(z, e) == avg(p, f) == 1
            assert G == avg(z, [mul(i, j) for i, j in zip(e, f)])
            assert E == avg(z, [power(i, d) for i in e])
            assert F == avg(z, [power(i, T) for i in f])
            count += 1
            prev = match.setdefault((c, G), (b, p, w, E, F))
            if first is None and E != prev[3] and F != prev[4]:
                first = c, G, *prev, b, p, w, E, F
    assert first
    print(m, T, v, count, *first)


print("m T v checks c G b p w E F b2 p2 w2 E2 F2")
for m, T in [(2, 2), (8, 2), (8, 8), (32, 2), (32, 32)]:
    test(m, T)
