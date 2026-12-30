"""Local sufficient stability test for cubic ratios with odd constants.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Run python3 -B cubic_test.py a b c d [e f] for
    (a+b theta+c theta^2)/(d+e theta+f theta^2), theta^3=2.
"""
from argparse import ArgumentParser
from math import gcd
from translates import obstruction_list, stage, two


def reduced(P, Q):
    a, b, c = P
    d, e, f = Q
    if not (a % 2 and d % 2):
        raise ValueError("Both constant coefficients must be odd.")
    A, B, C = d*d-2*e*f, 2*f*f-d*e, e*e-d*f
    den = d*A+2*(e*C+f*B)
    nums = (a*A+2*(b*C+c*B), a*B+b*A+2*c*C, a*C+b*B+c*A)
    g = gcd(den, *nums) * (-1 if den < 0 else 1)
    return tuple(t//g for t in (*nums, den))


def base(a, b, c, den):
    """Return (number of failed final inequalities, short loop) or a reason."""
    A = a-den
    x, y, r = ((b*b-A*c)*den, (2*c*c-A*b)*den, (A*A-2*b*c)*den)
    w = r+A**3+2*b**3+4*c**3-6*A*b*c
    if not all((x, y, r, w)):
        return "A rational weight is zero."
    u, b, c = map(two, (A, b, c))
    e, h = min(b, 2*c*c), min(2*c, 2*b*b)
    k = u if u < e*h else 1
    s, t = e*y, h*x
    if b >= 2*c*c:
        check, value = (r,w) if b == 2*c*c else (w,r)
        if check == 2*c*y:
            return "The forward link coefficient is zero."
        s = c*value
    if c >= b*b:
        check, value = (r,w) if c == b*b else (w,r)
        if check == 2*b*x:
            return "The reverse link coefficient is zero."
        t = b*value
    return int(s == k*x) + int(t == k*y), u < e*h


def decide(key):
    if not any(key[1:3]):
        return False, "Rational ratios are outside this test."
    data = base(*key)
    if isinstance(data, tuple):
        failures, short = data
        if not failures:
            return True, "Both comparisons pass (Corollary 6)."
        if short and failures == 1:
            return True, "One comparison passes with a short loop (Theorem 13)."
        data = ("Both comparisons fail with a short loop." if short
                else "A comparison fails when m=eh.")
    level = stage(obstruction_list(*key))
    if level < 5:
        return True, f"Additive or translated comparison (Theorem 8, stage {level})."
    return False, data + " " + ("A character is forced to be one." if level == 5
                               else "No connection was found with the tested labels.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("coefficients", type=int, nargs="+")
    args = parser.parse_args().coefficients
    if len(args) == 4:
        args.extend([0,0])
    if len(args) != 6:
        parser.error("Supply four or six integer coefficients.")
    P, Q = args[:3], args[3:]
    try:
        key = reduced(P,Q)
    except ValueError as exc:
        parser.error(str(exc))
    print("Reduced (a,b,c,d)", key)
    passed, reason = decide(key)
    print("Stable." if passed else "Inconclusive.", reason)
    if passed:
        H = max(sum(map(abs,P)), sum(map(abs,Q)))
        L = 4 + 3**21*(2*H)**6*(4*H+14)**6
        n0 = max(3, (L*L).bit_length())
        print(f"Non-APN for n >= {n0} coprime to 3 with unit denominator.")


if __name__ == "__main__":
    main()
