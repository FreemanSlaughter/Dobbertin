"""Verify the norm, tied-position and graph certificates using only Python."""
import csv
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from math import comb
from pathlib import Path

from norms import K, get_field, prime, root_free
from transfer import verify_transfer


def plus(p, q):
    return [x^y for x,y in zip(p,q)]


def norm_check(line):
    r,m,s,f,S,T,*p = line
    k = get_field(m,f)
    q = k.q
    mul,powk = k.mul,k.power
    assert len(p)==r and all(0<=v<q for v in line[4:])
    assert S>1 and T>1 and S!=T and mul(S,T)!=1
    p.append(1)
    assert root_free(k,p)
    # Compute the actual four norms by evaluating the factors at a root.
    # Work with L=cZ. N(A L+B) = (A c)^r P(B/(A c)).
    div = lambda x,y: mul(x,k.inv(y))
    a = k.inv(1^mul(S,T))
    b = k.inv(1^div(T,S))
    c = div(1^mul(S,T),S^T)
    assert len({0,1,a,a^1,b,b^1})==6

    def N(A,B):
        v = mul(A,c)
        value = mul(powk(v,r),k.eval(p,div(B,v)))
        assert value
        return value

    def poly(*args):
        ans = [1]
        for v in args:
            out = [0]*(len(ans)+len(v)-1)
            for i,x in enumerate(ans):
                for j,y in enumerate(v):
                    out[i+j] ^= mul(x,y)
            ans = out
        return ans

    N0,N1 = N(1,0),N(1,1)
    N01 = mul(N0,N1)
    xden,yden = [0,1,1],[1,1]
    numerators,norms = [],[]
    # These lists have coefficients in increasing powers of L.
    for A in (a,a^1):
        numerators.append(poly([b,A],[b^1,A]))
        norms.append(div(mul(N(A,b),N(A,b^1)),N01))
    for B in (b,b^1):
        numerators.append(poly([B,a],[B,a^1]))
        norms.append(div(mul(N(a,B),N(a^1,B)),N1))
    assert plus(*numerators[:2])==xden and plus(*numerators[2:])==yden+[0]
    assert len(set(norms))==4
    # The common derivative equation after the inverse output Frobenius.
    # Check it coefficient by coefficient as a polynomial in L.
    total = [0]*9
    for i,n in enumerate(norms):
        term = poly([powk(n,1<<((m-s)%m))], xden if i<2 else yden,
                    *[v for j,v in enumerate(numerators) if j!=i])
        for j,v in enumerate(term):
            total[j] ^= v
    assert not any(total)
    return r


def norm_records():
    with Path("polynomials.csv").open() as fp:
        rows = [tuple(map(int,line)) for line in csv.reader(fp)]
    want = {(3,m,s) for m in range(5,143) if prime(m) or m in (9,27,81)
            for s in range(2,m-1)}
    want |= {(5,m,s) for m in range(3,20) for s in range(2,m)}
    want |= {(r,m,s) for r in (7,11,19) for m in range(3,13) for s in range(m)}
    assert len(want)==len(rows)==2512 and {t[:3] for t in rows}==want
    with ProcessPoolExecutor(max_workers=6) as pool:
        totals = Counter(pool.map(norm_check,rows,chunksize=5))
    print('Irreducible polynomials and four norm values verified',dict(totals))


def collision_records():
    want = {(0,9,s) for s in range(9) if s not in (2,5,8)}
    for h in (9,27,81):
        lifts = {a+i*h for a in (2,h-1,(h+1)//2) for i in (0,1,2)}
        lifts -= {2,3*h-1,(3*h+1)//2}
        if h==81:
            lifts = {s for s in lifts if 2*s in (h+1,5*h+1)}
        want |= {(0,3*h,s) for s in lifts}
    want |= {(r,2,s) for r in (7,11,19) for s in (0,1)}
    with Path("collisions.csv").open() as fp:
        it = csv.reader(fp)
        assert next(it)==['r','m','s','modulus','x','y']
        records = [tuple(map(int,line)) for line in it]
    assert len(want)==len(records)==26 and {t[:3] for t in records}==want
    for r,m,s,f,x,y in records:
        n = m*max(r,1)
        k = K(n,f)
        assert 0<=x<k.q and 0<=y<k.q and x^y>1
        d = ((k.q-1)//((1<<m)-1) if r else 3) - (1<<s)
        d = (d-1)%(k.q-1)+1
        assert k.power(x,d)^k.power(x^1,d)==k.power(y,d)^k.power(y^1,d)
    print('26 direct derivative collisions verified through base degree 243')


def bounds():
    assert 2**139 < 22**32 < 2**143
    assert all(not prime(m) for m in range(140,149))
    # Upper bound for each twist in the quintic proof.
    assert (1024-4*247)*2**20 > 35*1024
    # Exact coefficient of the complete intersection bound.
    for ell,u,B,h in [(3,6,1758720004,81),(3,3,13856004,81),(6,3,4985484000007,243)]:
        coefficient = sum(comb(ell+i-1,i)*4**i*comb(2*u+ell-i,ell-i)
                          for i in range(ell+1))
        assert ell+1+4**u*5**ell*coefficient==B and B**(2*ell//3)<2**h
    print('Subtraction, quintic and tied-position thresholds verified')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    from affine import verify_affine
    bounds()
    collision_records()
    verify_transfer()
    norm_records()
    assert verify_affine() == 2035
    print("All 2035 affine graph entries verified")
