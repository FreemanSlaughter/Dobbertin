"""Counts and direct checks for the degree-31 classification.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
import math
from pathlib import Path
import sys

N=31
M=(1<<N)-1
K=(M-1)//(2*N)
BETA=pow(7,N,M)


def powers(d):
    return {(d<<j)%M for j in range(N)}


def orbit(d):
    return min(powers(d)|powers(pow(d,-1,M)))


def standard():
    gold={1+(1<<i) for i in range(1,N)}
    kasami={1+(1<<(2*i))-(1<<i) for i in range(1,N)}
    welch=(1<<15)+3
    niho=(1<<15)+(1<<23)-1
    cases=gold|kasami|{welch,niho,M-1}
    full=set()
    for e in cases:
        full.update(powers(e))
        full.update(powers(pow(e,-1,M)))
    classes={orbit(d) for d in cases}
    assert (len(full),len({min(powers(d)) for d in full}),len(classes))==(1953,63,32)
    return full,classes


def multiply(x,y):
    z=0
    while y:
        if y&1:
            z^=x
        x<<=1
        if x>M:
            x^=(1<<31)+9
        y>>=1
    return z


def power(x,n):
    z=1
    while n:
        if n&1:
            z=multiply(z,x)
        x=multiply(x,x)
        n>>=1
    return z


def pair(j):
    a=power(2,pow(BETA,j,M))
    return multiply(a,power(a^1,M-1))


def derivative(x,d):
    return power(x,d)^power(x^1,d)


def direct(d,x,y):
    assert 0<=x<=M and 0<=y<=M and (x^y)>1
    assert derivative(x,d)==derivative(y,d)


def counts():
    assert all(M%p for p in range(2,math.isqrt(M)+1))
    assert power(2,M)==1
    assert K==34636833 and 2*K==2*3*3*7*11*151*331
    assert math.gcd(2*K,N)==1 and pow(BETA,K,M)==M-1
    for p in (2,3,7,11,151,331):
        assert all(p%j for j in range(2,math.isqrt(p)+1))
        assert pow(BETA,2*K//p,M)!=1
    assert (M-1)//N==2*K and (2*K+2)//2==K+1


def sample(path):
    import struct
    size=Path(path).stat().st_size
    assert size==8*(K+1)
    with open(path,"rb") as f:
        for j in range(128):
            k=K*j//127
            f.seek(k*8)
            w,=struct.unpack('<Q',f.read(8))
            if w:
                i,t,b=w&65535,(w>>16)&65535,w>>32
                assert t<i and b<N
                direct(pow(BETA,k,M),pair(i),power(pair(t),1<<b))
    print('Direct derivative sample passed.')


def rows(path):
    pairs=[tuple(map(int,line.split())) for line in Path(path).read_text().splitlines()]
    assert pairs==sorted(set(pairs))
    for k,d in pairs:
        assert 0<=k<=K and d==pow(BETA,k,M)
    return pairs


def check(path):
    counts()
    full,expected=standard()
    kept=[d for k,d in rows(path)]
    assert len(kept)==len(expected) and {orbit(d) for d in kept}==expected
    assert set(kept)<=full
    print('normalized rows',K+1,'binary collisions',K+1-len(kept))
    print('standard classes',len(kept),'rotations',63,'exponents',len(full))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    if len(sys.argv)==3 and sys.argv[1]=='--sample':
        counts()
        sample(sys.argv[2])
    else:
        assert len(sys.argv) in (1,2)
        check(sys.argv[1] if len(sys.argv)==2 else 'unresolved.txt')
