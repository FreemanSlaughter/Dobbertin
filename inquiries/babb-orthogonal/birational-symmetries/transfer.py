"""Finite, exact trace identities for two unbounded families of base degrees."""
from collections import defaultdict
from functools import lru_cache


class Poly(frozenset):
    """F_2[x,y], as a set of exponent pairs."""
    def __add__(self, other):
        return Poly(self ^ as_poly(other))

    __radd__ = __add__

    def __mul__(self, other):
        ans = set()
        for a,b in self:
            ans.symmetric_difference_update((a+c,b+d) for c,d in as_poly(other))
        return Poly(ans)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n == 0:
            return as_poly(1)
        if n % 2:
            return self*self**(n-1)
        return Poly((2*a,2*b) for a,b in self**(n//2))

    def subst(self, x, y):
        return sum((x**i*y**j for i,j in self),Poly())


def as_poly(v):
    if isinstance(v, Poly):
        return v
    assert v in (0,1)
    return Poly([(0,0)]) if v else Poly()


X, Y = Poly([(1,0)]), Poly([(0,1)])
WEIGHT = {
    False: Poly((i,0) for i in (1,5,7,9,11,17,19,21)),
    True: Poly(
        [(1, 0), (3, 0), (1, 3), (5, 0), (3, 2), (5, 1), (3, 3),
        (5, 2), (3, 4), (1, 6), (5, 3), (7, 2), (5, 4), (3, 6),
        (1, 8), (9, 1), (5, 5), (9, 2), (7, 4), (5, 6), (1, 10),
        (11, 1), (7, 5), (5, 7), (1, 11), (9, 4), (7, 6), (5, 8),
        (3, 10), (1, 12), (13, 1), (11, 3), (9, 5), (7, 7), (1, 13),
        (7, 8), (5, 10), (3, 12), (15, 1), (13, 3), (5, 11), (17, 0),
        (15, 2), (13, 4), (11, 6), (7, 10), (3, 14), (1, 16), (13, 5),
        (9, 9), (7, 11), (5, 13)])
}


def cubic():
    x,y = X,Y
    z = x*x+x
    p = [z*(y*y+y+1)**2,
         x**7+x**6*y**2+x**6+x**5*y**2+x**3*y**2+x*y**2+x+y**4,
         x**8+x**7+x**6*y**2+x**5*y**2+x**4*y**2+x**3*y**2+x**3+x**2+x+y**4,
         z*(z+1)**3]
    # S = x, T = x+1. Verify all three constraints as polynomial identities.
    assert p[0]*(z+1)**3 == p[3]*(y**2+y+1)**2
    for b in (0,1):
        s,t,t_u = x+b,x+(1-b),y+(1-b)
        assert sum(c*(t_u**2*s**i+t**3*s**(3-i))
                   for i,c in enumerate(p)) == Poly()
    a,b,c,d = p
    delta = b*c+a*d
    return {(0,1):delta, (1,0):d*d, (1,1):c*c+b*d}, d*delta


def system(half):
    matrix, H = cubic()
    if not half:
        return ({ij:f.subst(X,X**4) for ij,f in matrix.items()},
                {None:H.subst(X,X**4)*WEIGHT[False]})
    pair = {(2*i+j,2*k+l):f.subst(X,Y*Y)*g.subst(Y,X)
            for (i,k),f in matrix.items() for (j,l),g in matrix.items()}
    # The extra entry is a square root. Store the square of the full boundary.
    extra = {ij:f.subst(X,Y*Y)*(H.subst(X,Y*Y)*WEIGHT[True])**2
             for ij,f in matrix.items()}
    return pair, extra


def transitions(T):
    out = defaultdict(list)
    for (i,j),p in T.items():
        for a,b in p:
            out[i,a%2,b%2].append((j,(a+1)//2,(b+1)//2))

    def step(i,a,b):
        for j,r,s in out[i,a%2,b%2]:
            yield (j,a//2+r,b//2+s)
    return step


# All linear algebra below is over F_2. Each integer stores one matrix row.
def sparse_product(A,B):
    out = []
    for x in A:
        v = 0
        while x:
            bit = x & -x
            v ^= B[bit.bit_length()-1]
            x ^= bit
        out.append(v)
    return out


def product(A,B):
    out = [0]*len(A)
    for i in range(0,len(B),7):
        block = [0]
        for x in B[i:i+7]:
            block += [b^x for b in block]
        out = [a^block[(x>>i)&127] for a,x in zip(out,A)]
    return out


def transpose(A,n):
    cols = [0]*n
    for i,x in enumerate(A):
        while x:
            b = x & -x
            cols[b.bit_length()-1] ^= 1<<i
            x ^= b
    return cols


def split(A):
    """Return UV = A. The rows of V are the first independent rows of A."""
    pivots = {}
    U,V,idx = [],[],[]
    for i,t in enumerate(A):
        z = 0
        while t:
            a = t.bit_length()
            if a not in pivots:
                new = 1 << len(V)
                pivots[a] = t,z^new
                z = new
                V.append(A[i])
                idx.append(i)
                break
            r,s = pivots[a]
            t ^= r
            z ^= s
        U.append(z)
    assert product(U,V) == A
    return U,V,idx


def identity(half):
    T,tail = system(half)
    if half:
        size,deg_x,deg_y,u,rank = 4,24,32,9,326
    else:
        size,deg_x,deg_y,u,rank = 2,32,0,5,14
    assert all(a<=deg_x and b<=deg_y for f in T.values() for a,b in f)
    states = [(i,a,b) for i in range(size) for a in range(deg_x+1)
              for b in range(deg_y+1)]
    ix = {v:i for i,v in enumerate(states)}
    step = transitions(T)
    N = []
    for v in states:
        mask = 0
        for dest in step(*v):
            mask ^= 1<<ix[dest]
        N.append(mask)
    power = N
    for _ in range(u-1):
        power = sparse_product(N,power)
    U,V,idx = split(power)
    assert len(V) == rank
    C = sparse_product([N[i] for i in idx],U)
    assert product(C,V) == product(V,N)

    # Aggregate the boundary on the final state, including the columns of V.
    bins = defaultdict(int)
    for (j,a,b),v in zip(states,transpose(V,len(states))):
        if not v:
            continue
        if half:
            k,l = divmod(j,2)
            for i in range(2):
                for r,s in tail.get((l,i),()):
                    assert s%2 == 0 and r<=96 and s<=128
                    if (b+r)%2 == 0:
                        bins[2*i+k,(b+r)//2,a+s//2] ^= v
        else:
            for r,s in tail[None]:
                assert r<=64 and s==0
                bins[j,a+r,0] ^= v

    # Seven initial steps suffice to move both carries into the core.
    columns = [U]
    for _ in range(7):
        columns.append(sparse_product(N,columns[-1]))

    @lru_cache(None)
    def row(start,d):
        if start in ix:
            return columns[d][ix[start]]
        assert d>0
        v = 0
        for dest in step(*start):
            v ^= row(dest,d-1)
        return v

    live = [v for v in bins if bins[v]]
    B = product(transpose((bins[v] for v in live),rank),[row(v,7) for v in live])
    # The sequence of first differences is annihilated by the characteristic
    # polynomial of C. Checking rank+1 consecutive ones suffices.
    for a in range(rank+1):
        assert sum((r>>i)&1 for i,r in enumerate(B))%2 == 1
        if a<rank:
            B = product(B,C)
    print('Cubic trace identity', 'half' if half else 'fixed',
          'states',len(states),'rank',rank,'traces',rank+1)


def verify_transfer():
    identity(False)
    identity(True)


if __name__ == '__main__':
    verify_transfer()
