"""The closing polynomial of a cut chain, specialized at random points.

See survey.md for the setup. f(x) = x^a * sigma(x) with sigma^ell = F^j.
G(X, U) = g(X) + U h(X), g = (X+1)^a, h = X^a + (X+1)^a is the derivative of
X^a * U in direction one.  A collision is a pair of chains
    p_0 -> p_1 -> ... -> p_{ell-1} -> F^j p_0,   p_i = (x_i, y_i),
with G(x_i, x_{i+1}) = G(y_i, y_{i+1}) at every link.  Fixing p_0 and
x_1..x_{ell-2} leaves one unknown X = x_{ell-1}; it is a root of
    C(X) = G(X, u) + G(alpha X + beta, v),
cleared of denominators.  This module factors C at random specializations.
"""
import random
import sys
from collections import Counter
from gf2poly import Field


def g_h(F, a, x):
    gx = F.pw(x ^ 1, a)
    return gx, F.pw(x, a) ^ gx


def M_poly(F, a, u):
    """(1+u)(X+1)^a + u X^a for a > 0; for a = -m < 0 the numerator
    (1+u) X^m + u (X+1)^m of G(X,u) over (X(X+1))^m."""
    m = abs(a)
    xp = [0] * m + [1]
    x1p = F.ppow([1, 1], m)
    if a > 0:
        return F.padd(F.pscale(x1p, u ^ 1), F.pscale(xp, u))
    return F.padd(F.pscale(xp, u ^ 1), F.pscale(x1p, u))


def closing_poly(F, a, j, ell, s, t, mids):
    """C(X) at the point (s, t, mids) of the space of open chains, or None
    when the point is not in general position."""
    if not a or ell < 2 or len(mids) != ell-2:
        raise ValueError("nonzero coefficient and ell-2 interior values required")
    jm, jp = max(-j, 0), max(j, 0)
    x, y = F.pw(s, 1 << (jm % F.r)), F.pw(t, 1 << (jm % F.r))
    u, v = F.pw(s, 1 << (jp % F.r)), F.pw(t, 1 << (jp % F.r))
    for nx in list(mids) + [None]:
        if x in (0, 1) or y in (0, 1):
            return None
        gx, hx = g_h(F, a, x)
        gy, hy = g_h(F, a, y)
        if hx == 0 or hy == 0:
            return None
        al, be = F.div(hx, hy), F.div(gx ^ gy, hy)
        if nx is None:
            break
        x, y = nx, F.mul(al, nx) ^ be
    A = M_poly(F, a, u)
    B = F.pcompose_affine(M_poly(F, a, v), al, be)
    if a > 0:
        return F.padd(A, B)
    m = -a
    dx = F.ppow([0, 1, 1], m)                         # (X(X+1))^m
    dy = F.pcompose_affine(dx, al, be)                # (Y(Y+1))^m
    return F.padd(F.pmul(A, dy), F.pmul(B, dx))


def sample(a, j, ell, r=12, trials=400, seed=0):
    F = Field(r)
    rnd = random.Random(seed)
    pats = Counter()
    nonsq = 0
    done = 0
    for _ in range(100*trials):
        if done >= trials:
            break
        s, t = rnd.randrange(2, F.q), rnd.randrange(2, F.q)
        if t in (s, s ^ 1):
            continue
        mids = [rnd.randrange(2, F.q) for _ in range(ell - 2)]
        C = closing_poly(F, a, j, ell, s, t, mids)
        if not C:
            continue
        rad, sqf = F.squarefree_part(C)
        if not sqf:
            nonsq += 1
        pats[(len(C) - 1, tuple(F.ddf_degrees(rad)))] += 1
        done += 1
    if done != trials:
        raise ValueError("could not obtain enough nonzero specializations")
    return pats, nonsq


if __name__ == "__main__":
    a, j, ell = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    r = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    trials = int(sys.argv[5]) if len(sys.argv) > 5 else 400
    pats, nonsq = sample(a, j, ell, r, trials)
    print(f"a={a} j={j} ell={ell} r={r}: non-squarefree {nonsq}/{trials}")
    for (deg, pat), c in sorted(pats.items(), key=lambda kv: -kv[1])[:14]:
        print(f"  deg {deg}  {pat}: {c}")
