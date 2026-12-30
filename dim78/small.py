"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from math import gcd
from rows import orbit, standard


def direct(n,tail):
    m=2**n-1
    powers=[1]*m
    logs=[0]*(m+1)
    x=1
    for i in range(m):
        powers[i]=x
        logs[x]=i
        x=(x<<1)^((x>>(n-1))*(m+1+tail))
        assert (x==1)==(i==m-1)
    good={}
    for d in range(1,m):
        if d!=min(orbit(d,n)):
            continue
        seen={1}
        for x in range(2,m,2):
            y=powers[(d*logs[x])%m]^powers[(d*logs[x+1])%m]
            if y in seen:
                break
            seen.add(y)
        else:
            good[d]=seen
    assert set().union(*(orbit(d,n) for d in good))==standard(n)
    print('degree',n,'rotation classes',len(good))
    return good,powers,logs


def extras():
    # The three triples come from Report II, all/witnesses.dat.
    m=2**26-1
    def mul(a,b):
        z=0
        while b:
            if b&1:
                z^=a
            a<<=1
            b>>=1
            if a>m:
                a^=m+1+27
        return z
    def power(x,d):
        z=1
        while d:
            if d&1:
                z=mul(z,x)
            d>>=1
            x=mul(x,x)
        return z
    assert power(3,m)==1 and all(power(3,m//p)!=1 for p in (3,2731,8191))
    bad=set()
    for d,x,y in [(28671,33557204,40960499),(5680491,33557584,12419314),
                  (5418315,33558106,37986613)]:
        assert 0<=x<=m and 0<=y<=m and (x^y)>1
        assert power(x,d)^power(x^1,d)==power(y,d)^power(y^1,d)
        bad.add(d)
    return bad


def lift26():
    good,powers,logs=direct(13,27)
    extras26=extras()
    m=8191
    N=8193
    C=[0,3]
    for i in range(2,N+1):
        v=C[-1]
        C.append(C[-2]^(powers[(logs[v]+logs[3])%m] if v else 0))
    assert C[-1]==0 and all(C[1:N])
    left=set()
    for e,image in good.items():
        candidates={t for t in range(3,N//2+1,3) if gcd(N,t)==3}
        for j in range(1,256,2):
            candidates={t for t in candidates
                        if powers[(logs[C[(j*t)%N]]-e*logs[C[j]])%m] not in image}
        for t in candidates:
            d=e+((e-t)*pow(2,-1,N)%N)*m
            left.add(min(orbit(d,26)))
    assert left=={min(orbit(d,26)) for d in standard(26)}|extras26
    print('degree 26 rotation classes',len(left)-len(extras26))


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    direct(6,3)
    lift26()
