"""Field arithmetic independent of the C++ histogram computation."""
from itertools import combinations

n = 17
mod = (1<<n) | 9


def mul(x, y):
    z = 0
    while y:
        if y&1:
            z ^= x
        y >>= 1
        x <<= 1
        if x>>n:
            x ^= mod
    return z


def L(x):
    f = [x]
    for i in range(13):
        f.append(mul(f[-1], f[-1]))
    return f[0] ^ f[2] ^ mul(123858, f[5]) ^ mul(50194, f[13])


def kernel():
    # Binary elimination with input labels, one per monomial.
    pivot = {}
    roots = []
    for i in range(n):
        x = 1<<i
        v = L(x)
        while v:
            j = v.bit_length()-1
            if j not in pivot:
                pivot[j] = v,x
                break
            w,y = pivot[j]
            v ^= w
            x ^= y
        if v==0:
            roots.append(x)
    return roots


def width(S):
    return min(max((a*(j-b))%n for j in S) for b in S for a in range(1,n))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    # Prime n. The monic degree-n modulus has no binary root and divides
    # X^(2^n)-X, so it is irreducible.
    assert mod&1 and mod.bit_count()%2
    x = 2
    for _ in range(n):
        x = mul(x,x)
    assert x==2
    S = {0,2,5,13}
    U = {0,1,3,7}
    assert {(8*i+1)%n for i in S}==U
    assert max(width(A) for A in combinations(range(n),3))==4
    roots = kernel()
    assert len(roots)==6
    span = {0}
    for v in roots:
        span |= {x^v for x in span}
    assert len(span)==64 and all(L(x)==0 for x in span)
    print("Witness basis",roots)
    print("All 64 roots checked. All three-element supports have width at most four.")
