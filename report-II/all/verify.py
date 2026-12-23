"""Check all logged survivors. Full recomputation of the ranges requires run.sh."""
import re
import sys
import math
from pathlib import Path
from fields import irreducible

def check(test,*context):
    if not test:
        raise ValueError(context)

def rotate(d,n):
    return min((d<<i)%((1<<n)-1) for i in range(n))

def standard(n):
    M = (1<<n)-1
    ans = set()
    for i in range(1,n):
        if math.gcd(i,n)==1:
            ans.update(((1<<i)+1,(1<<(2*i))-(1<<i)+1))
    if n%5==0:
        i = n//5
        ans.add(sum(1<<(i*j) for j in range(1,5))-1)
    if n%2:
        t=n//2
        ans.update((3+(1<<t),(1<<t)+(1<<((3*t+1)//2 if t%2 else t//2))-1,M-1))
        ans.update([pow(x,-1,M) for x in ans])
    return {rotate(x,n) for x in ans}

def witness(n,p,d,x,y):
    check(irreducible(p,n), 'reducible modulus', n,p)
    check(0<=x<1<<n and 0<=y<1<<n and x^y>1,'inputs',n,d)
    def mul(a,b):
        c=0
        while b:
            if b&1:
                c ^= a
            b >>= 1
            a <<= 1
            if a>>n:
                a ^= (1<<n)|p
        return c
    def power(x):
        y=1
        for b in bin(d)[2:]:
            y=mul(y,y)
            if b=='1':
                y=mul(y,x)
        return y
    check(power(x)^power(x^1)==power(y)^power(y^1),'bad collision',n,d)

def verify(m,wits):
    n=2*m
    q=1<<m
    rows=Path(f'l{m}.log').read_text().splitlines()
    base,known=standard(m),standard(n)
    head=dict(pair.split('=') for pair in rows[0].split())
    check(int(head['m'])==m and int(head['q'])==q,m,'header')
    check(irreducible(int(head['tail']),m),m,'modulus')
    check(len(base)==int(head['base']) and len(known)==int(head['known']),m,'families')
    inputs=set()
    outputs=set()
    counts=[0]*4
    for line in rows[1:]:
        a,b,*ds=line.split()
        e=int(a.split('=')[1])
        check(e not in inputs and len(ds)==int(b.split('=')[1]),'row',m,e)
        inputs.add(e)
        for value in ds:
            d=int(value.rstrip('?'))
            check(rotate(d,m)==e and rotate(d,n)==d and d not in outputs,'normalization',n,e,d)
            outputs.add(d)
            if d in known:
                counts[0]+=1
            elif d%(q+1)==0:
                counts[1]+=1
            elif any(d==rotate(q+1+(1<<i),n) for i in range(1,m)):
                counts[2]+=1
            else:
                check((n,d) in wits,'unresolved',n,d)
                counts[3]+=1
    check(inputs==base and known<=outputs,'coverage',n)
    print(n,len(base),len(outputs),*counts)
    return counts

if __name__=='__main__':
    wits=set()
    for line in Path('witnesses.dat').read_text().splitlines():
        row=tuple(map(int,line.split()))
        witness(*row)
        wits.add((row[0],row[2]))
    print('n base_classes survivors standard multiple_of_q_plus_one cubic direct')
    dims=list(map(int,sys.argv[1:])) or [9,10,11,12,13,14,15,22,23,24,25,26,27,28,30]
    for m in dims:
        verify(m,wits)
