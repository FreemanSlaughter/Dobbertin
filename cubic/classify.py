"""Locate the proof for a fixed irrational cubic ratio.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
import argparse
from math import gcd, inf


def reduced(P, Q):
    a, b, c = P
    d, e, f = Q
    if not (a % 2 and d % 2):
        raise ValueError("Both constant coefficients must be odd.")
    i, j, k = d*d-2*e*f, 2*f*f-d*e, e*e-d*f
    den = d*i+2*(e*k+f*j)
    nums = (a*i+2*(b*k+c*j), a*j+b*i+2*c*k, a*k+b*j+c*i)
    g = gcd(den, *nums) * (-1 if den < 0 else 1)
    return tuple(t//g for t in (*nums, den))


def inverse(key):
    a, b, c, d = key
    return reduced((d, 0, 0), (a, b, c))


def two(x):
    return x & -x if x else inf


def standard(key):
    """For an integral Gold or Kasami expression, the index is v_theta(R-1)."""
    a, b, c, d = key
    if d != 1 or a != 1:
        return None
    ell = min(i + 3*(two(t).bit_length()-1)
              for i, t in ((1,b), (2,c)) if t)
    k = 1 << (ell//3)
    s = (k, 0) if ell % 3 == 1 else (0, k)
    if (b, c) == s:
        return "Gold", ell
    if (b, c) == (2*s[1]**2-s[0], s[0]**2-s[1]):
        return "Kasami", ell
    return None


def locate(key):
    """Exact, homogeneous weights. Inputs are primitive, with d positive."""
    a, b, c, d = key
    if not (b or c):
        raise ValueError("Rational ratios are outside this theorem.")
    assert d > 0 and a % 2 and d % 2
    a -= d
    u, B, C = map(two, (a, b, c))
    N = a**3 + 2*b**3 + 4*c**3 - 6*a*b*c
    x, y, r = d*(b*b-a*c), d*(2*c*c-a*b), d*(a*a-2*b*c)
    w = r+N
    if not x*y*r*w:
        return "zeros"
    if len({v//two(v) for v in (x, y, r, w)}) == 1:
        return "equal"
    if u < min(2*B*C, 2*B**3, 4*C**3):
        return "short"
    if B == 2*C*C or C == B*B:
        return locate(inverse(key))
    if B < 2*C*C and C < B*B:
        assert B*y != x and 2*C*x != y
        return "direct"
    if B > 2*C*C:
        D, m, z, s = C, 4*C**3, x, 2*C*y
    else:
        assert C > B*B
        D, m, z, s = B, 2*B**3, y, 2*B*x
    # z here includes an extra factor D, the power of two in S.
    assert two(r) >= 2*two(N) and two(s) == two(N)
    assert two(z) >= D*two(N) and s*D != m*z
    if z == D*r:
        return "simultaneous" if s == w else "full"
    if s != w:
        return "indirect"
    if z == D*w:
        return "coincident"
    return "link odd" if two(z) == D*two(N) else "link even"


def classify(key):
    if not any(key[1:3]):
        raise ValueError("Rational ratios are outside this theorem.")
    for inverted, data in enumerate((key, inverse(key))):
        match = standard(data)
        if match:
            name, ell = match
            return name, ell, bool(inverted)
    return locate(key), None, False


def normalize(values):
    if not any(values):
        raise ValueError("The numerator and denominator must be nonzero.")
    v = min(j+3*(two(t).bit_length()-1)
            for j,t in enumerate(values) if t)
    result = [0,0,0]
    for j,t in enumerate(values):
        a, b = divmod(j-v, 3)
        assert a <= 0 and t % (1 << -a) == 0
        result[b] = t >> -a
    assert result[0] % 2
    return v, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coefficients", type=int, nargs="+",
                        help="a b c d [e f] for (a+b theta+c theta^2)/(d+e theta+f theta^2)")
    a = parser.parse_args().coefficients
    if len(a) == 4:
        a += [0, 0]
    if len(a) != 6:
        parser.error("Use four or six integers.")
    try:
        vp, p = normalize(a[:3])
        vq, q = normalize(a[3:])
        key = reduced(p, q)
        name, ell, inverted = classify(key)
    except ValueError as error:
        parser.error(str(error))
    print("Removed theta power", vp-vq)
    print("Reduced (a,b,c,d)", key)
    if ell is not None:
        print("Standard exception.", name, "index", ell, "inverted", inverted)
        return
    print("Stable by the draft classification. Case", name)
    H = max(sum(map(abs, p)), sum(map(abs, q)))
    L = 4 + 3**21*(2*H)**6*(4*H+14)**6
    n0 = max(3, (L*L).bit_length())
    print(f"Non-APN for n >= {n0} coprime to 3 with unit denominator.")


if __name__ == "__main__":
    main()
