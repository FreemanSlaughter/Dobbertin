"""Exact single-direction tests for the cubic path problem.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

To run from the paths directory with the existing scripts:
    python3 -B extra.py remaining.csv
Use --output for the remaining box cases and --search-output for the
remaining search cases. Run --help for optional paths.
"""
from argparse import ArgumentParser
from collections import Counter
from csv import reader, writer
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import inf
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

HERE = Path(__file__).resolve().parent


def two(z):
    if not z:
        return inf
    a, d = z.numerator, z.denominator
    return (a & -a) if d % 2 else Fraction(a & -a, d & -d)


def product(a,b):
    # Laurent polynomials over F2 with rational exponents.
    result=set()
    for u in a:
        for v in b:
            result.symmetric_difference_update({u+v})
    return result


def mul(a,b):
    return product(a[0],b[0]),product(a[1],b[1])


def add(a,b):
    return product(a[0],b[1]) ^ product(a[1],b[0]), product(a[1],b[1])


def div(a,b):
    assert b[0]
    return mul(a,(b[1],b[0]))


def frob(a,k):
    assert k>0 and k&(k-1)==0
    return tuple({u*k for u in part} for part in a)


def frac(t):
    assert t
    return ({t},{0,t})


def equal(x,y,r,w,b,c,links,i,p,m):
    # V_01, V_10 and both leading tests in the equality case.
    one=({0},{0})
    weights=(x,y)
    V=[]
    for k,d,a,l in ((0,b,c,2*c),(1,2*c,b,2*b)):
        if d<a*l:
            V.append(one)
            continue
        num=add(frac(w if d>a*l else r),frac(l*weights[1-k]))
        den=add(frac(w),frac(r))
        V.append(frob(div(num,den),a))
    j=1-i
    Sjj=add(frac(weights[j]),frac(weights[j]*m))
    Sji=mul(V[j],add(frac(weights[j]),frac(links[j][2])))
    W=add(one,mul(frob(V[j],p),frob(V[i],m)))
    G=add(frob(Sjj,p),mul(frob(Sji,p),frob(V[i],m)))
    assert W[1] and G[1]
    return bool(W[0] and G[0])



def test(a, B, C, den, code):
    """Test the oriented ratio (a+B theta+C theta^2)/den."""
    assert den > 0 and den % 2 and a % 2 and (B or C)
    assert 1 <= code <= 5
    A = a - den
    norm = A**3 + 2*B**3 + 4*C**3 - 6*A*B*C
    r, y, x = (Fraction(den*k, norm) for k in
               (A*A - 2*B*C, 2*C*C - A*B, B*B - A*C))
    w = r + 1
    if not all((x, y, r, w)):
        assert code == 1
        return "zero weight"
    u, b, c = map(two, (A, B, C))
    e, h = min(b, 2*c*c), min(2*c, 2*b*b)
    m = min(u, e*h)
    assert all(isinstance(k, int) for k in (e, h, m))
    k0 = m if m < e*h else 1
    # Character coordinates after division by D0, with D1/D0=theta.
    Q = ((r, y, x), (2*x, r, y), (2*y, 2*x, r))
    P2 = (2*y, 2*x, w)
    links = []
    for i, direct, first, last in ((0, b, c, 2*c), (1, 2*c, b, 2*b)):
        j = 1-i
        if direct < first*last:
            T, v = Q[j], direct
        else:
            if direct > first*last:
                T, extra = Q[2], P2
            else:
                T, extra = P2, Q[2]
            if extra[2] == last*Q[j][2]:  # V_ij vanishes
                assert code == 2+i
                return "zero V"
            v = first
        assert isinstance(v, int)
        links.append(tuple(v*value for value in T))
    s, t = (link[2] for link in links)
    bad = [i for i in (0, 1) if links[i][2] == k0*Q[i][2]]
    assert bad and code == 4+bad[0]
    if m == e*h:
        return "m=eh"
    if len(bad) != 1:
        return "both bad"
    i = bad[0]
    j = 1-i
    assert m < e*h and k0 == m and links[j][2] != m*Q[j][2]
    if m*m > e*h:
        # With the V terms nonzero, S vanishes precisely for s=x or t=y.
        return "pass >" if s != x and t != y else "zero S"
    delta = tuple(v-m*z for v, z in zip(links[i], Q[i]))
    assert delta[2] == 0
    alpha, beta = delta[i], delta[j]
    p = (e, h)[i]
    # Check Delta=alpha D_i + beta D_j independently in the power basis.
    D = ((A, B, C), (2*C, A, B))
    Qraw = ((den, 0, 0), (0, den, 0), (0, 0, den))
    direct, first, last = ((b, c, 2*c), (2*c, b, 2*b))[i]
    if direct < first*last:
        raw, v = Qraw[j], direct
    elif direct > first*last:
        raw, v = Qraw[2], first
    else:
        raw, v = (2*B, 2*C, a), first
    assert all(v*raw[k]-m*Qraw[i][k] == alpha*D[i][k]+beta*D[j][k]
               for k in range(3))
    if not beta:
        return "zero beta"
    if two(beta) == p:
        if direct > first*last:
            assert last == 2*first and p == first*last
            z = last*Q[j][2]
            if m*m < e*h and -1 != (m-1)*z:
                return "pass tie <"
            if m*m == e*h and z != m*r+m+1:
                return "pass tie ="
            return "pass later"
        return "beta tie"
    if m*m == e*h:
        return "pass =" if equal(x,y,r,w,b,c,links,i,p,m) else "m^2=eh"
    return "pass <"


def box(path):
    seen = set()
    with path.open(newline="") as f:
        for row in reader(f):
            a, b, c, d, code, stage = map(int, row)
            key = (a, b, c, d)
            assert stage in (5, 6) and key not in seen
            seen.add(key)
            yield key, code, stage


def outside(mod):
    for (j, *Q), code, _, _ in mod.cases():
        P = Q[:]
        P[j % 3] += 1 << (j//3)
        yield mod.reduced(P, Q), code, None


def census(rows, mod, translates, output):
    counts = Counter()
    unresolved = []
    for key, code, original_stage in rows:
        assert mod.miss(*key) == code
        stage = translates.stage(translates.obstruction_list(*key))
        if original_stage is not None:
            assert stage == original_stage
        label = test(*key, code)
        a, b, c, d = key
        inverse = mod.reduced((d, 0, 0), (a, b, c))
        other = test(*inverse, code)
        # First filter by translations, then use either orientation.
        outcome = label
        if not label.startswith("pass") and other.startswith("pass"):
            outcome = "by inversion"
        counts[code, outcome, stage] += 1
        if stage >= 5 and not (outcome.startswith("pass") or outcome == "by inversion"):
            unresolved.append((*key, code, stage, outcome))
    if output:
        with output.open("w", newline="") as f:
            writer(f, lineterminator="\n").writerows(unresolved)
    print("Disposition       code 1  code 2  code 3  code 4  code 5   total")

    def show(name, choose):
        result = [sum(n for (c, k, stage), n in counts.items()
                      if c == code and choose(k, stage)) for code in range(1, 6)]
        print(f"{name:16}" + ''.join(f"{v:8}" for v in result+[sum(result)]))
        return sum(result)

    for label in ("zero weight", "zero V", "m=eh", "both bad", "m^2=eh", "zero S",
                  "zero beta", "beta tie", "pass >", "pass =", "pass <", "pass tie <", "pass tie =", "pass later", "by inversion"):
        show(label, lambda k, t: k == label)
    total = show("Total", lambda k, t: True)
    show("As given", lambda k, t: k.startswith("pass"))
    show("Either way", lambda k, t: k.startswith("pass") or k == "by inversion")
    show("Translated", lambda k, t: t < 5)
    for label in ("pass >", "pass =", "pass <", "pass tie <", "pass tie =", "pass later", "by inversion"):
        show("New "+label, lambda k, t: k == label and t >= 5)
    show("Total new", lambda k, t: (k.startswith("pass") or k == "by inversion") and t >= 5)
    left = show("Remain", lambda k, t: not k.startswith("pass") and k != "by inversion" and t >= 5)
    assert len(unresolved) == left
    return total, left


def load(name, path):
    spec = spec_from_file_location(name, path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("remaining", type=Path)
    parser.add_argument("--search", type=Path, default=HERE.parent/"cubic-search"/"check.py")
    parser.add_argument("--translates", type=Path, default=HERE/"translates.py")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--search-output", type=Path)
    args = parser.parse_args()
    mod = load("cubic_search_check", args.search)
    translates = load("cubic_translates", args.translates)
    print("Translated census remainder")
    first = census(box(args.remaining), mod, translates, args.output)
    assert first == (4141,2819)
    print("Extra cubic search")
    second = census(outside(mod), mod, translates, args.search_output)
    assert second == (2879,1605)


if __name__ == "__main__":
    main()
