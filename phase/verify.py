"""Small independent checks for Low Walsh bits and derivative rank.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Run with Python 3.10+ and assertions enabled.
"""
from fractions import Fraction as F
from math import comb, gcd
from random import Random


def moments():
    def psi(x):
        return F(17, 2)*x*x-x**4
    for h in range(2, 11):
        b = F(4, 2**h)
        mean = sum(max(psi(j*b), psi(4-j*b)) for j in range(2**h))/2**h
        assert mean == (F(33, 4) if h == 2 else F(991, 120)-5*b*b/12+b**4/30)
    def integral(x):
        return F(289, 3)*x**3-F(136, 5)*x**5+F(16, 7)*x**7
    assert (integral(F(3,2))+integral(F(5,2))-integral(2))/2 == F(10964,105)
    assert sum(F(comb(17,j), 2**(17+(j+1)//2)) for j in range(18)) < F(1,16)
    # 1/sqrt(2) < 708/1000 and 2^(-27/2) < 2^(-13).
    assert F(854,1000)**27 < ((1-F(1,2**13))/8)**2
    print('Exact grid, Fourier integral and rank cutoffs checked')


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i in pivots:
                x ^= pivots[i]
            else:
                pivots[i] = x
                break
    return len(pivots)


def check_tail(r, ranks):
    for s in range(r):
        assert sum(v <= s for v in ranks)*2**r <= len(ranks)*sum(comb(r,i) for i in range(s+1))


def minors():
    rand = Random(2017)
    for n in range(2, 9):
        for _ in range(24):
            a = [[rand.randrange(2**n) for _ in range(n)] for _ in range(n)]
            for i in range(n):
                for j in range(i):
                    a[i][j] = a[j][i]
            r = rank(a[i][i] for i in range(n))
            ranks = [rank(sum(((x&v).bit_count()%2)<<j for j,v in enumerate(row)) for row in a)
                     for x in range(2**n)]
            check_tail(r, ranks)
    print('168 random binary symmetric matrix pencils checked')


def orb(j, M):
    t = j
    while True:
        yield t
        t = 2*t%M
        if t == j:
            break


def field(n):
    q, M = 1<<n, (1<<n)-1
    for p in range(q+1,2*q,2):
        x, powers = 1, []
        while True:
            powers.append(x)
            x <<= 1
            if x >= q:
                x ^= p
            if x == 1:
                break
        if len(powers) == M:
            break
    assert len(powers) == M
    logs = [0]*q
    for j,x in enumerate(powers):
        logs[x] = j
    def power(x,d):
        return powers[logs[x]*d%M] if x else 0
    def trace(x):
        v = 0
        for j in range(n):
            v ^= power(x,1<<j)
        assert v in (0,1)
        return v
    return power, [trace(x) for x in range(q)]


def walsh(n, d, power, tr):
    # The array index of the Walsh transform is the vector
    # representing x -> Tr(ax) in the dual of the polynomial basis.
    q = 1<<n
    w = [1-2*tr[power(x,d)] for x in range(q)]
    for i in range(n):
        for j in range(q):
            if j>>i&1:
                a = j^(1<<i)
                w[a], w[j] = w[a]+w[j], w[a]-w[j]
    # Recover field indexing by multiplying by powers of the primitive element.
    alpha = [power(2,i) for i in range(q-1+n)]
    dual = [sum(tr[alpha[i+j]]<<j for j in range(n)) for i in range(q-1)]
    assert len(set(dual)) == q-1 and 0 not in dual
    row = [0]*q
    for i,j in enumerate(dual):
        row[alpha[i]] = w[j]
    assert sum(y*y for y in row) == q*q
    return row


def difference_degree(t, n, h):
    # Multilinear integer coefficients by subset inversion.
    c = t[:]
    degree = 0
    for i in range(n):
        for j in range(2**n):
            if j>>i&1:
                c[j] -= c[j^(1<<i)]
    for j,v in enumerate(c):
        v %= 2**h
        if j and v:
            valuation = (v & -v).bit_length()-1
            degree = max(degree, j.bit_count()+h-1-valuation)
    return degree


def census(n):
    M, k = (1<<n)-1, n//2
    power, tr = field(n)
    wt = [j.bit_count() for j in range(M)]
    rot = [min(orb(j,M)) for j in range(M)]
    reps = [j for j in range(1,M) if rot[j] == j]
    units = [j for j in reps if gcd(j,M) == 1]
    small = [j for j in units if wt[j] <= 2]
    answer = {}
    for d in units:
        if rot[pow(d,-1,M)] < d:
            continue
        layers = [(wt[j]+wt[-d*j%M],j) for j in reps if wt[j]+wt[-d*j%M] <= k+1]
        if not layers:
            continue
        lam,j0 = min(layers)
        if lam > k:
            continue
        h = k+2-lam
        arr = answer.setdefault(lam,[0]*5)
        arr[0] += 1
        us = ([i*pow(j0,-1,M)%M for i in small] if gcd(j0,M)==1 else units)
        good = [u for u in us if all(wt[u*j%M] <= 2+l-lam for l,j in layers)]
        if not good:
            continue
        arr[1] += 1
        row = walsh(n,d,power,tr)
        assert all(y%2**lam == 0 for y in row)
        arr[4] += int(sum(y**4 for y in row) == 2*(M+1)**3)
        linear = quadratic = False
        for u in good:
            e = -u*pow(d,-1,M)%M
            t = [(row[power(x,e)]//2**lam)%2**h for x in range(M+1)]
            assert difference_degree(t,n,h) <= h+1
            # All orbit sizes divide odd n, so the trace counts each term oddly.
            low = [u*j%M for l,j in layers if l==lam]
            assert all((v-sum(tr[power(x,j)] for j in low))%2 == 0 for x,v in enumerate(t))
            r = rank(sum(((t[(1<<i)^(1<<j)]^t[1<<i]^t[1<<j])&1)<<j
                         for j in range(n)) for i in range(n))
            assert (r==0) == all(wt[j]==1 for j in low)
            linear |= not r
            quadratic |= bool(r)
        arr[2] += linear
        arr[3] += quadratic
    print('n =', n)
    for lam in sorted(answer, reverse=True):
        print('  lambda =', lam, *answer[lam])


def cubic(n):
    # Rotation-symmetric cubics on the even-weight representation of Frobenius.
    rand = Random(2026+n)
    m = len(list(orb(1,n)))
    t = 1
    while 2*t*t < m:
        t += 1
    M = (1<<n)-1
    masks = [j for j in range(M) if j.bit_count()==3 and j==min(orb(j,M))]
    basis = [(1<<j)^(1<<(n-1)) for j in range(n-1)]
    vectors = [j+((j.bit_count()%2)<<(n-1)) for j in range(1<<(n-1))]
    for _ in range(12):
        terms = [x for a in masks if rand.randrange(2) for x in orb(a,M)]
        B = {x: sum(x&y == y for y in terms)%2 for x in vectors}
        def tensor(x,y,z):
            return B[x]^B[y]^B[z]^B[x^y]^B[y^z]^B[x^z]^B[x^y^z]
        rows = [[sum(tensor(x,y,z)<<j for j,z in enumerate(basis)) for y in basis] for x in basis]
        if not any(any(row) for row in rows):
            continue
        ranks = []
        for x in vectors:
            matrix = [0]*(n-1)
            for i,row in enumerate(rows):
                if x>>i&1:
                    matrix = [a^b for a,b in zip(matrix,row)]
            ranks.append(rank(matrix))
        check_tail(t,ranks)
    print('Cubic rank distributions checked at n =',n)


if __name__ == '__main__':
    assert __debug__
    moments()
    minors()
    for n in (7,11,13):
        cubic(n)
    print('Columns: classes, admissible, linear possible, quadratic possible, APN among admissible')
    for n in (7,9,11,13,15):
        census(n)
