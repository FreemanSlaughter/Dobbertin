"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from math import gcd, lcm


def orbit(d, n):
    return {d * 2**j % (2**n-1) for j in range(n)}


def standard(n):
    m = 2**n-1
    s = set()
    for i in range(1, n):
        if gcd(i, n) == 1:
            s.update((1 + 2**i, 1 - 2**i + 4**i))
    if n % 5 == 0:
        s.add(m//(2**(n//5)-1)-2)
    if n % 2:
        t = n//2
        s.update((-1, 2**t+3, 2**t+2**((3*t+1)//2 if t%2 else t//2)-1))
        s.update(pow(d, -1, m) for d in list(s))
    return set().union(*(orbit(d,n) for d in s))


def rows():
    n=39
    table={}
    for j in range(1, 20):
        if gcd(j, n) == 1:
            for typ,e in ((1,1+2**j),(2,1-2**j+4**j)):
                table.setdefault(min(orbit(e,n)), (typ,j,e))
    small={k:standard(2*k) for k in (3,13)}
    period=lcm(9,8193)
    assert period==24579 and (2**n+1)%period==0
    base=standard(n)
    expected=standard(2*n)
    seen=set()
    for e0 in sorted({min(orbit(d,n)) for d in base}):
        typ,j,e=table.get(e0,(0,0,e0))
        A={k:{d%(2**k+1) for d in small[k] if (d-e)%(2**k-1)==0} for k in small}
        R={t for t in range(period) if t%9 in A[3] and t%8193 in A[13]}
        if not R:
            continue
        assert len(R)==4 and {period-t for t in R}==R
        r,s=sorted(R)[:2]
        B={d%(2**n+1) for d in expected if (d-e)%(2**n-1)==0}
        if not B:
            yield typ,j,e,r,s,0
            continue
        assert len(B)==2 and sum(B)==2**n+1
        t,=[t for t in B if t%period in (r,s)]
        M=2**n-1; N=M+2
        d=e+((e-t)*pow(2,-1,N)%N)*M
        assert d in expected
        seen.update(orbit(d,2*n))
        yield typ,j,e,r,s,t
    assert seen==expected


if __name__=='__main__':
    if not __debug__:
        raise ValueError("Run without -O")
    a=list(rows())
    assert len(a)==23

    for row in a:
        print(*row)
