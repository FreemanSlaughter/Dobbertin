"""Audit the full class census and run rows, leaving the long rank loops to C++."""
from math import gcd
from collections import defaultdict
from csv import DictReader
from middle import predicted

def read(name):
    with open(name) as file:
        for row in DictReader(file):
            yield tuple(int(x) for x in row.values())

def phi(N):
    a=N
    p=2
    while p*p<=N:
        if N%p==0:
            a=a//p*(p-1)
            while N%p==0:
                N//=p
        p+=1
    if N>1:
        a=a//N*(N-1)
    return a

A=defaultdict(dict)
for f in ['ranks.csv','ranks23.csv']:
    for n,d,e,r in read(f):
        assert d not in A[n]
        A[n][d]=(e,r)
assert set(A)=={7,11,13,17,19,23}
for n,a in A.items():
    L=1<<(n-1)
    M=2*L-1
    rot=lambda z:min((z<<i)%M for i in range(n))
    cls=lambda z:min(rot(z),rot(pow(z,-1,M)))
    t=n//2
    known={cls(z) for z in [(1<<t)+3,(1<<t)+(1<<((3*t+1)//2 if t%2 else t//2))-1,M-1]}
    for j in range(1,n):
        known.update([cls(1+(1<<j)),cls(1-(1<<j)+(1<<(2*j)))])
    count=0
    for d,(e,r) in a.items():
        assert 1<=d<=e<M and d==rot(d) and e==rot(pow(d,-1,M))
        count+=n if d==e else 2*n
        assert r%2==0 and 0<=r<=L and r%n in {0,1}
        assert r==L or L-r>=2*n
    assert count==phi(M)
    assert known=={d for d,(e,r) in a.items() if r==L}
    best=max(r for e,r in a.values() if r<L)
    winners=[d for d,(e,r) in a.items() if r==best]
    assert all(d&(d+1)==0 or e&(e+1)==0 for d,(e,r) in a.items() if r==best)
    print(n,len(a),len(known),best,L-best,'d',winners)

runs=defaultdict(dict)
for n,t,r in read('runs.csv'):
    runs[n][t]=r
    if t in (3,n//2):
        assert r==predicted(n,t)
    if n in A:
        d=(1<<t)-1
        M=(1<<n)-1
        e=min((pow(d,-1,M)<<i)%M for i in range(n))
        assert A[n][min(d,e)][1]==r
assert set(runs)=={11,13,17,19,23,29,31}
for n,row in runs.items():
    assert set(row)==set(range(2,n//2+1))
    row[n//2+1]=1<<(n-1)
    for t in range(n//2+2,n):
        row[t]=row[n+1-t]
    assert all(row[t]==row[pow(t,-1,n)] for t in range(2,n))
    assert {t for t,r in row.items() if r==1<<(n-1)}=={2,n//2+1,n-1}
    print('single runs',n,'checked')
