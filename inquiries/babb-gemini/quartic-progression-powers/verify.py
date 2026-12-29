"""Exact checker for auxiliary graph powers in derivative rows."""

from fractions import Fraction as Q
from functools import cache, lru_cache
from math import factorial, gcd, comb, prod
from pathlib import Path
import csv
import gc

HERE = Path(__file__).resolve().parent

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

CASES = [
    (97, 18, 5, 7, 20, 1007, 356854282156436),
    (97, 37, 8, 5, 90, 160173, 395053063308354),
    (103, 16, 6, 7, 32, 1392, 3105235737160228),
    (103, 19, 11, 3, 1160, 2085595, 2905627618613945),
    (107, 23, 5, 8, 10, 1007, 12729537765783374)
]


def lengths(length, s, mask):
    W = [[0]*length for i in range(length)]
    alt = [None]*length
    ds = [1]*length
    for i in range(length):
        for j in range(4):
            q, k = divmod(i*s % length + j*s, length)
            assert (i+j)*s % length == k
            W[i][(i+j)%length] = 1 << q
    assert mask < 1 << length
    for i in range(length):
        if mask >> i & 1:
            ds[i] = W[i][(i+1)%length]
            assert ds[i] > 1
            for j in range(len(W)):
                W[j].append(W[j][i] if i != j else 0)
            alt[i] = len(W)
            W.append([0 if h == 1 and j == i else h//ds[i]
                      for j,h in enumerate(W[i])])
    return W, ds, alt


def minors(W):
    # Append the last row to every nonzero smaller minor.
    size = len(W)
    tables = [{0:1}]
    for I in range(1,1<<size):
        i = I.bit_length()-1
        old = tables[I^(1<<i)]
        row = {}
        for j,w in enumerate(W[i]):
            if not w:
                continue
            col = 1<<j
            for J,D in old.items():
                if not (J&col):
                    t = D*w
                    if (J>>j).bit_count()&1:
                        t = -t
                    row[J|col] = row.get(J|col,0)+t
        tables.append({j:v for j,v in row.items() if v})
    return tables


def factors(matrix):
    """Integer outer products by primitive column elimination."""
    mat = [row[:] for row in matrix]
    terms = []
    while True:
        available = []
        for j in range(16):
            div = gcd(*(row[j] for row in mat))
            if div:
                for i in range(16):
                    if mat[i][j]:
                        available.append((abs(mat[i][j])//div, i,j,div))
        if not available:
            break
        _,i,j,div = min(available)
        col = tuple(row[j]//div for row in mat)
        val = col[i]
        row = tuple(mat[i])
        assert all(y % val == 0 for y in row), (val,row)
        row = tuple(y//val for y in row)
        for k, a in enumerate(col):
            for l, b in enumerate(row):
                mat[k][l] -= a*b
        terms.append((col,row))
    assert all(matrix[i][j] == sum(x[i]*y[j] for x,y in terms)
               for i in range(16) for j in range(16))
    return terms


def local_coeffs(w, d):
    @cache
    def factor(ordinary, aux, variant, tag):
        # b and v are the slots taken by the main and joint rows.
        # t and h are the slots taken by a pure box and a projection.
        z = [0]*16
        for b in range(16):
            if ordinary == 0 and b or ordinary == 2 and not b:
                continue
            if (tag == "L" and b&1) or (tag == "O" and b):
                continue
            for v in range(0,16,2):
                if aux == 0 and v or aux == 2 and not v or b&v:
                    continue
                for t in range(0,16,2):
                    if (v|b)&t:
                        continue
                    for h in range(2):
                        if h & b:
                            continue
                        if not t:
                            if h or tag != "F":
                                continue
                            coeff = 1
                        else:
                            if h and variant == "A":
                                continue
                            coeff = (d if h else d-1)*(-1 if tag=="F" else 1)
                        weight = factorial(b.bit_count())*factorial(v.bit_count())
                        weight *= factorial(t.bit_count())
                        for j in range(4):
                            if b>>j&1:
                                weight *= w[j]
                            if (t|v)>>j&1:
                                weight *= w[j]//d
                        z[b|t|v|h] += coeff*weight
        return z
    return factor


def one_row(w,d, put):
    side = local_coeffs(w,d)

    @cache
    def transitions(xt,yt,r,alt,v):
        # xt,yt: 0 nontight, 1 tight ordinary, 2 tight shortened
        # r,alt,v: 1 interior, 2 upper endpoint, 0 lower endpoint
        tab = [[0]*16 for _ in range(16)]
        forms = []
        if v != 1:
            forms.append(("A", "F" if d == 1 else "FL", 1, 0, 0))
        if d > 1:
            forms.extend([("A","FL",1-d,v,2-v),("C","FO",d-1,v,2-v)])
        for version, labels, coeff, ax,ay in forms:
            for x in labels:
                for y in labels:
                    sign = coeff
                    if r == 1:
                        if x=="O" or y=="O":
                            continue
                        if (xt and xt != 1+(x=="L")) or (yt and yt != 1+(y=="L")):
                            continue
                        left = right = 1
                    elif x=="O" and y=="O":
                        left = right = 0
                        sign *= -1
                    elif x=="O" or y=="O":
                        left,right = (0,2) if x=="O" else (2,0)
                    else:
                        left = alt if (x=="L" and xt) or (y=="L" and yt) else r
                        right = 2-left
                    X = side(left,ax,version,x)
                    Y = side(right,ay,version,y)
                    for i,a in enumerate(X):
                        if a and not (xt and i&1):
                            for j,b in enumerate(Y):
                                if b and not (yt and j&1):
                                    tab[i][j] += sign*a*b
        return tuple((put(X,0 if xt else 2), put(Y,0 if yt else 1)) for X,Y in factors(tab))
    return transitions


def evaluate(length, W, ds):
    steps = []

    @cache
    def put(row, condition):
        table = {}
        for a in range(8):
            for b, coef in enumerate(row):
                use = a|b
                if not coef or a&b:
                    continue
                if not use&1 and condition == 2 or use&1 and not condition:
                    continue
                key = a, use>>1
                table[key] = table.get(key,0)+(-coef if condition==1 and not use&1 else coef)
        steps.append([(i,j,v) for (i,j),v in table.items() if v])
        return len(steps)-1

    local = [one_row([W[i][(i+j)%length] for j in range(4)],ds[i],put)
             for i in range(length)]

    # On each list, multiply either half of the cyclic product first.
    # Transpose the second half so a dot product gives the final trace.
    @lru_cache(50000)
    def subproduct(key):
        if not key:
            return tuple(int(i==j) for i in range(8) for j in range(8))
        tail = subproduct(key[1:])
        m = [0]*64
        for a,b,v in steps[key[0]]:
            i, j = 8*a, 8*b
            for k in range(8):
                m[i+k] += v*tail[j+k]
        return tuple(m)

    lookup = {}
    matrices = []

    def product_id(key, transpose):
        sig = key, transpose
        if sig not in lookup:
            m = subproduct(key)
            if not any(m):
                lookup[sig] = -1
                return -1
            if transpose:
                m = tuple(m[8*j+i] for i in range(8) for j in range(8))
            lookup[sig] = len(matrices)
            matrices.append(m)
        return lookup[sig]


    @lru_cache(400000)
    def dot(i,j):
        return sum(a*b for a,b in zip(matrices[i],matrices[j]) if a and b)

    @lru_cache(30000)
    def group(key, transpose):
        from itertools import product
        terms = []
        for choices in product(*key):
            x,y = zip(*choices)
            u = product_id(x,transpose)
            if u<0:
                continue
            v = product_id(y,transpose)
            if v>=0:
                terms.append((u,v))
        return terms

    split = length//2
    def run(states):
        a = group(tuple(states[:split]),False)
        if not a:
            return 0
        b = group(tuple(states[split:]),True)
        val = 0
        for x,y in a:
            for u,v in b:
                left = dot(x,u)
                if left:
                    val += left*dot(y,v)
        return val

    return local, run


def compute(n, t, l, s, mask, expected, ans):
    W,ds,alt = lengths(l,s,mask)
    assert prod(1+sum(row) for row in W) < 2**42
    assert max(map(max,W)) <= 32 and max(ds) <= 4
    for d in sorted(set(ds)-{1}):
        check_slices(d)
    local,run = evaluate(l,W,ds)
    dim = len(W)
    T = minors(W)
    # Reverse lexicographic cost with an integer specialization.
    # The maximal minor bounds each coefficient in a Cramer numerator.
    lim = max(abs(x) for row in T for x in row.values())
    costs = [(2*lim+2)**i for i in range(dim)]
    active = [(i,1<<i,a,1<<a if a is not None else 0) for i,a in enumerate(alt)]
    total = count = 0
    pos = [0]*dim
    cols = [[] for _ in range(dim)]
    for i,row in enumerate(W):
        cols[i] = [(j,h) for j,h in enumerate(row) if h]
    for I, row in enumerate(T):
        if not row:
            continue
        skip = sum(b for i,k,a,b in active if not I&k)
        # Compute the determinants with the cost column appended.
        aug = {}
        sign = 1
        rem = I
        while rem:
            i = rem.bit_length()-1
            bit = 1<<i
            c = sign*costs[i]
            for J,D in T[I^bit].items():
                aug[J] = aug.get(J,0)+c*D
            sign = -sign
            rem ^= bit
        for J,D in row.items():
            if J&skip:
                continue
            count += 1
            for i in range(dim):
                pos[i] = 0
            pending = J
            sign = 1 if D>0 else -1
            while pending:
                j = pending.bit_length()-1
                bit = 1<<j
                pos[j] = sign*aug[J^bit]
                assert pos[j]
                pending ^= bit
                sign = -sign
            D = abs(D)
            states = []


            for i,k,a,b in active:
                u = pos[i]
                v = pos[a] if b else 0
                if u*v>0:
                    break
                xt = 2 if v<0 else int(u<0)
                yt = 2 if v>0 else int(u>0)
                if I&k:
                    main = other = 1
                else:
                    residual = D*costs[i] - sum(z*pos[j] for j,z in cols[i])
                    assert residual and residual+u
                    main = 2*int(residual>0)
                    # A shortened diagonal subtracts one from the
                    # matrix entry and adds its multiplier back.
                    other = 2*int(residual+u>0)
                if not b:
                    extra = 0
                elif I&b:
                    extra = 1
                else:
                    left = D*costs[a]-sum(z*pos[j] for j,z in cols[a])
                    assert left
                    extra = 2*int(left>0)
                options = local[i](xt,yt,main,other,extra)
                if not options:
                    break
                states.append(options)
            else:
                total += D*run(states)
    assert count == expected and total == ans
    print(f"n={n}, step {t}    {count:,} nonzero minors    B={total}", flush=True)



def check_slices(d):
    # Nonempty C. Check each monomial D(w) and D_1(w) separately.
    # The joint box dimension is at most six.
    for j in range(7):
        fact = factorial(j)
        val0 = int(j == 0)
        avg = Q(fact, d**j)
        for h in (0, 1):
            first = sum(comb(j, i) * Q(factorial(i+h), (d+1)**(i+h+1))
                        * Q(factorial(j-i), d**(j-i+1)) for i in range(j+1))
            second = Q(fact, (d+1)**(j+1))
            if h:
                second += Q(factorial(j+1), (d+1)**(j+2))
            assert d*d*(first+second)-d*val0 == d*(avg-val0)

        # Empty C. Integrate t^h(t+z)^j with h=0,1.
        def convolution(h):
            return [comb(j, i)*factorial(j-i+h) for i in range(j+1)]

        def average(poly):
            return sum(c*Q(factorial(i), d**i) for i, c in enumerate(poly))

        r = convolution(0)
        r2 = convolution(1)
        assert d*r[0]-(d-1)*average(r) == avg
        assert d*r2[0]-(d-1)*average(r2)-d*(average(r)-r[0]) == avg


def main():
    with (HERE/"cases.csv").open() as inp:
        reader = csv.reader(inp)
        assert next(reader) == [
            "n", "t", "length", "s", "selected_mask", "minors", "bound"
        ]
        rows = [tuple(map(int, row)) for row in reader]
    assert rows == CASES
    source = "".join((HERE/"transfer.tex").read_text().split())
    for n, t, l, s, mask, count, bound in rows:
        selected = ",".join(str(i) for i in range(l) if mask >> i & 1)
        line = f"{n}&{t}&{l}&{s}&{selected}&{count}&{bound}"
        assert source.count(line) == 1
        assert n > l >= 4 and gcd(l, s) == gcd(n, 3*s*l) == 1
        assert l*t % n in (s, n-s) and len({i*t % n for i in range(4)}) == 4
        assert 0 < bound < 2**64 and bound*bound < 2**n
        compute(n, t, l, s, mask, count, bound)
        gc.collect()
    print("Verified all five strict progression exclusions.")


if __name__ == "__main__":
    main()
