"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from math import gcd
from pathlib import Path
import sys


def rot(d,n):
    return min((d<<i)%(2**n-1) for i in range(n))


def families(n):
    M=2**n-1
    A=set()
    for i in range(1,n):
        if gcd(i,n)==1:
            A.update((1+2**i,1-2**i+4**i))
    if n%5==0:
        A.add(M//(2**(n//5)-1)-2)
    if n%2:
        k=n//2
        A.update((-1,2**k+3,2**k+2**((3*k+1)//2 if k%2 else k//2)-1))
        A.update(pow(x,-1,M) for x in list(A))
    return {rot(d,n) for d in A}


def logs(m,tail):
    q=2**m
    E=[]
    L=[0]*q
    x=1
    for i in range(q-1):
        E.append(x)
        L[x]=i
        x=(x<<1)^((x>>(m-1))*(q+tail))
        assert (x==1)==(i==q-2)
    return E,L


def tiny(n,tail):
    q=2**n
    E,L=logs(n,tail)
    good=set()
    for d in range(1,q):
        image={1}
        for x in range(2,q,2):
            image.add(E[(L[x]*d)%(q-1)]^E[(L[x+1]*d)%(q-1)])
        if len(image)==q//2:
            good.add(d)
    A=families(n)
    assert {(d<<j)%(q-1) for d in A for j in range(n)}==good
    print('direct',n,'classes',len(A),'powers',len(good))


def parse(line):
    return {k:int(v) for k,v in (e.split('=') for e in line.split())}


def load():
    sections={}
    for line in Path('bases.log').read_text().splitlines():
        if line.startswith('m='):
            a=parse(line)
            m=a['m']
            assert m not in sections
            rows={}
        elif line.startswith('e='):
            head,*values=line.split()
            e=int(head[2:])
            assert e not in rows
            rows[e]=list(map(int,values))
        else:
            b=parse(line)
            sections[m]=(a,rows,b)
    assert set(sections)==set(range(16,22))
    return sections


def extra(m,rows):
    return {d for r in rows.values() for d in r}-families(2*m)


if __name__=='__main__' and sys.argv[1:]==['--extra']:
    for m,(_,rows,_) in load().items():
        for d in sorted(extra(m,rows)):
            print(m,d)


def factors(n):
    p=2
    while p*p<=n:
        if n%p==0:
            yield p
            while n%p==0:
                n//=p
        p+=1
    if n>1:
        yield n


def phi(n):
    value=n
    for p in factors(n):
        value-=value//p
    return value


def field(m,h):
    q=2**m
    M,N=q-1,q+1
    c=h['c']
    tail=h['tail']
    assert 0<tail<q and 0<c<q
    def mul(a,b):
        z=0
        while b:
            if b&1:
                z^=a
            a<<=1
            if a>=q:
                a^=q+tail
            b>>=1
        return z
    def times(x,y):
        a,b=x&M,x>>m
        u,v=y&M,y>>m
        s=mul(b,v)
        return (mul(a,u)^s)|((mul(b,u)^mul(a,v)^mul(c,s))<<m)
    def power(x,d):
        y=1
        while d:
            if d&1:
                y=times(y,x)
            x=times(x,x)
            d>>=1
        return y
    assert power(2,M)==1 and all(power(2,M//p)!=1 for p in factors(M))
    assert power(q,N)==1 and all(power(q,N//p)!=1 for p in factors(N))
    return power


def audit():
    for n,p in ((3,3),(4,3),(5,5),(6,3),(7,3),(8,29)):
        tiny(n,p)
    ws={}
    for line in Path('witnesses.txt').read_text().splitlines():
        m,d,x,y=map(int,line.split())
        assert (m,d) not in ws
        ws[m,d]=(x,y)
    total=extra_count=0
    for m,(a,rows,b) in load().items():
        power=field(m,a)
        q=2**m
        assert set(rows)==families(m)
        assert b['rotation_classes']==sum(2**gcd(j,m) for j in range(m))//m-1
        assert b['APN_classes']==len(rows)
        lifts=len(rows)*phi((q+1)//(3 if m%2 else 1))//2
        assert b['lifts']==lifts
        left=set()
        for e,ds in rows.items():
            for d in ds:
                assert d==rot(d,2*m) and rot(d,m)==e
                assert gcd(d,q*q-1)==3
                left.add(d)
        known=families(2*m)
        assert known<=left
        for d in sorted(left-known):
            x,y=ws.pop((m,d))
            assert 0<=x<q*q and 0<=y<q*q and x^y>1
            assert power(x,d)^power(x^1,d)==power(y,d)^power(y^1,d)
        total+=lifts
        extra_count+=len(left-known)
        positives={(d<<j)%(q*q-1) for d in known for j in range(2*m)}
        print('base',m,'classes',len(rows),'dimension',2*m,'lifts',lifts,
              'extra',len(left-known),'standard classes',len(known),'powers',len(positives))
    assert not ws
    print('total lifts',total,'direct exclusions',extra_count)


if __name__=='__main__' and sys.argv[1:]!=['--extra']:
    if not __debug__ or len(sys.argv)!=1:
        raise ValueError('Run without -O or other arguments')
    audit()
