"""Exact integer tests for the signed fraction theorem. Python 3.10+."""
from math import gcd,isqrt
from csv import DictReader
from collections import defaultdict

def excluded(a):
    i=(a-1)&(1-a)
    return a==1+i or a==i*i-i+1

def bound(n,a,b):
    """Return a guaranteed even defect for parameters covered by the theorem."""
    Q=1<<n
    L=abs(a-b)
    pi=L&-L
    L//=pi
    if a>0:
        k=b
        D=a*b-3
        g=k*(2+(b-4)*D)+D*D
        U=(a*b+1)//2
    else:
        D=-3*a*b-3
        k=3*b
        g=k*(2+(b-2)*D)+D*D
        U=1-a*b
    # G=g/k. Use ceiling of N because the point count is integral.
    N=Q+1-10*D-isqrt(g*g*Q)//k
    pts=max((N+pi)//(pi+1),N-(pi+1)*L*L,0)
    return 2*((pts+8*U-1)//(8*U))

def orbit(x,n):
    M=(1<<n)-1
    return min((y<<j)%M for y in (x,pow(x,-1,M)) for j in range(n))

def catalog(n):
    M=(1<<n)-1
    targets={}
    limit=9*(isqrt(M+1)+1)
    for b in range(1,limit,2):
        if b**3>limit:break
        if gcd(M,b)!=1:continue
        inv=pow(b,-1,M)
        for t in range(b+2,isqrt(limit//b)+1,2):
            if gcd(t,b*M)!=1:continue
            for a in (t,-t):
                if a>0 and b==1 and excluded(a):continue
                B=bound(n,a,b)
                if not B:continue
                d=orbit((a*inv)%M,n)
                targets[d]=max(targets.get(d,0),B)
    return targets

if __name__=='__main__':
    R=defaultdict(dict)
    for f in ('ranks.csv','ranks23.csv'):
        with open(f) as data:
            for row in DictReader(data):
                n,d,e,r=map(int,row.values())
                R[n][d]=(1<<(n-1))-r
    print('n,certified classes')
    for n in (7,11,13,17,19,23,29,31,37,41,43,47,53):
        cert=catalog(n)
        if n in R:
            for d,B in cert.items():
                assert R[n][d]>=B,(n,d,B,R[n][d])
        print(n,len(cert),flush=True)
    assert bound(37,-5,3)==2146093414
