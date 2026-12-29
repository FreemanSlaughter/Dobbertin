#!/usr/bin/env python3
"""Independent finite-field checks for positive.tex. Run with Python 3.

The coefficient test solves the first equation directly as a series,
then expands the second by polynomial convolution. The pole checks use
the identity branch of Delta=qb, also when r>1, in which case b in
the pole calculation is replaced by B=b/r. These are tests, not proofs.
"""
from array import array
from math import gcd

if not __debug__:
    raise SystemExit("Run without -O so the checks are enabled.")


def field(n):
    """Certify that x generates every nonzero residue modulo the mask."""
    global logs, exps, order
    order = (1 << n) - 1
    mask = {8: 0x11D, 12: 0x1053, 20: 0x100009}[n]
    logs = array("i", [-1]) * (order + 1)
    exps = array("i", [0]) * order
    x = 1
    for i in range(order):
        assert x and logs[x] == -1
        logs[x], exps[i] = i, x
        x <<= 1
        if x > order:
            x ^= mask
    assert x == 1


def power(x, n):
    if not x:
        assert n >= 0
        return int(n == 0)
    return exps[logs[x] * n % order]


def times(*args):
    if 0 in args:
        return 0
    return exps[sum(logs[x] for x in args) % order]


def root(n):
    assert order % n == 0
    return exps[(order // n) % order]


def p(x):
    return times(x, power(x ^ 1, -1))


def add(u, v):
    return [x ^ y for x, y in zip(u, v)]


def mul(u, v):
    n = len(u)
    result = [0] * n
    for i, x in enumerate(u):
        if x:
            for j, y in enumerate(v[:n-i]):
                if y:
                    result[i+j] ^= exps[(logs[x] + logs[y]) % order]
    return result


def poly_power(u, n):
    v = [1] + [0] * (len(u)-1)
    while n:
        if n & 1:
            v = mul(u, v)
        n >>= 1
        if n:
            u = mul(u, u)
    return v


def inc(u):
    return [u[0] ^ 1] + u[1:]


def F(X, Y, a, b):
    return add(mul(poly_power(X, a), poly_power(Y, b)),
               mul(poly_power(inc(X), a), poly_power(inc(Y), b)))


def expand(x, y, a, b, q, m):
    """Solve F(X(t),y+t)=c successively, without critical formulas."""
    X = [x] + [0] * (m+1)
    Y = [y, 1] + [0] * m
    # Extract the linear coefficient in X from one extra evaluation.
    jac = F([x, 1], [y, 0], a, b)[1]
    inv = power(jac, -1)
    for i in range(1, m+2):
        X[i] = times(inv, F(X[:i+1], Y[:i+1], a, b)[i])
    row = F(X, Y, a, b)
    assert not any(row[1:])
    image = F(Y, poly_power(X, q), a, b)
    assert not any(image[1:m])
    return row[0], image[0], image[m], image[m+1]


def two_part(n):
    return n & -n


def coefficients(a, b, k, xi_order, samples=3):
    q = 1 << k
    E, r = two_part(a-1), gcd(a-1, b)
    g = min(q, E)
    P, Q = (a-1)//(r*g), q*b//(r*g)
    xi = root(xi_order)
    zeta = power(xi, P)
    assert power(zeta, r) == 1
    delta = q*b*b - a*(a-1)
    exceptional = E > q and delta == q*b and zeta == 1
    m = E if exceptional else g
    checked = 0
    for i in range(1, 200):
        v = exps[i]
        V, W = power(v, P), times(xi, power(v, -Q))
        Z = times(power(V, a), power(W, b))
        if 1 in (V, W, Z) or V == Z:
            continue
        assert times(power(W, a-1), power(V, q*b)) == 1
        x, y, z = p(V), p(W), p(Z)
        if x == y:
            continue
        yy = times(y, y ^ 1)
        if exceptional:
            assert z == y
            s = E // q
            d = times(power(yy, -E), power(x ^ power(y, s), q),
                      power(x ^ y, -q))
            c = times(d, y ^ power(y, q))
        else:
            t = times(y ^ z, power(x ^ z, -1), power(yy, -1))
            c = d = 0
            if E == g:
                d = power(yy, -E)
                c = times(y ^ power(y, E), d)
            if q == g:
                d ^= power(t, q)
                c ^= times(y ^ power(x, q), power(t, q))
        if not c or not d:
            continue
        row, M, C, D = expand(x, y, a, b, q, m)
        assert row == times(Z ^ 1, power(V ^ 1, -a), power(W ^ 1, -b))
        assert M == times(power(W ^ 1, 1-a), power(V ^ 1, -q*b))
        assert (C, D) == (times(c, M), times(d, M))
        assert expand(x ^ 1, y ^ 1, a, b, q, m) == (row, M, C, D)
        checked += 1
        if checked == samples:
            break
    assert checked == samples
    print(f"(a,b,k)=({a},{b},{k}), ord(xi)={xi_order}, m={m}, "
          f"{checked} translated pairs" + (" [z=Y]" if exceptional else ""))
    return checked


def ord_series(v):
    return next(i for i, x in enumerate(v) if x)


def local_monomial(z, n):
    # (z+t)^n by the binary binomial formula, even for very large n.
    return [power(z, n-i) if i & n == i else 0 for i in range(130)]


def pole_test(a, b, k, u_order, b_order=None):
    q = 1 << k
    E, r = two_part(a-1), gcd(a-1, b)
    s, U, B = E//q, (a-1)//(r*E), b//r
    assert E > q and q*b*(b-1) == a*(a-1) and a % B == 0
    assert U % u_order == 0 and u_order > 1
    if b_order:
        assert B % b_order == 0 and b_order > 1
    R = two_part(U+B)
    ratios = []
    for index in [1, u_order] + ([b_order] if b_order else []):
        z = root(index)
        # Literal rational expressions X=V/(1+V), Y=1/(1+v^B).
        V = local_monomial(z, s*U)
        dx, dy = inc(V), inc(local_monomial(z, B))
        ox, oy = ord_series(dx), ord_series(dy)

        def ord_X_plus_Y_power(j):
            denom = poly_power(dy, j)
            return ord_series(add(mul(V, denom), dx)) - ox - j*oy

        # Y+Y^q=(1+(1+v^B)^(q-1))/(1+v^B)^q.
        first = ord_series(inc(poly_power(dy, q-1))) - q*oy
        ord_T = (E+1)*first + 2*E*oy + q*(
            ord_X_plus_Y_power(s) - ord_X_plus_Y_power(1))
        pole_c = a*ox + (b-1)*oy
        if index == 1:
            assert -ord_T == q + E*(q-1-R)
        elif index == u_order:
            assert ord_T == (E+1 if (q-1) % u_order == 0 else 0)
        else:
            assert -ord_T == q*(E+1)-2*E+q*(s-1)
        if ratios:
            x, y = ratios[0]
            assert x*pole_c != -ord_T*y
        ratios.append((-ord_T, pole_c))
    print(f"pole test k={k}, R={R}, U-root order {u_order}, "
          f"signed T poles {[x for x, _ in ratios]}")
    return len(ratios)


def main():
    field(12)
    # Ordinary branches, both fractional linear cases, both monomial
    # cases, the zero-difference case, and exceptional identity branches.
    cases = [
        (3, 5, 1, 1), (3, 5, 3, 1), (5, 5, 1, 1), (13, 9, 3, 1),
        (85, 15, 5, 3), (15, 21, 1, 7), (21, 15, 1, 5),
        (145, 51, 3, 9), (33, 3, 7, 1), (9, 9, 3, 1),
        (7, 3, 1, 1), (7, 3, 1, 3), (5, 3, 1, 1),
        (289, 51, 5, 9), (21, 15, 1, 1), (1105, 391, 3, 1),
    ]
    pairs = sum(coefficients(*case) for case in cases)
    # Pell recurrence in Z[sqrt(2)] preserves x^2-2y^2 = -7.
    # The last case realizes R=q and a competing pole with Y+Y^q=0.
    x, y = 1, 2
    poles = 0
    for j in range(180):
        x, y = 3*x+4*y, 2*x+3*y
        if j in (11, 35, 83, 179):
            assert x % 4 == 1 and y % 8 == 2
            poles += pole_test((x+1)//2, (y//2+1)//2, 3, 7)
    field(8)
    poles += pole_test(697, 493, 1, 3, 17)
    pairs += coefficients(697, 493, 1, 1)
    field(20)
    pairs += coefficients(51, 35, 1, 25)
    print(f"Verified {pairs} translated pairs and {poles} pole valuations.")


if __name__ == "__main__":
    main()
