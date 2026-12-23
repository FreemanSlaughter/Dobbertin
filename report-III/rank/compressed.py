"""Check the prime orbit matrix directly from the binary split formula."""
from math import gcd
from universal import moments, rank, field
from collections import Counter

def rank_rows(rows):
    basis={}
    for x in rows:
        while x:
            i=x.bit_length()
            if i not in basis:
                basis[i]=x
                break
            x ^= basis[i]
    return len(basis)

def check(n,exps):
    M=(1<<n)-1
    I=[i for i in range(M) if all(i <= ((i<<j)%M) for j in range(1,n))]
    s=((1<<(n-1))-1)//n
    assert len(I)==2*s+1
    mul,power=field(n)
    tables=[]
    for i in I:
        row=[]
        for j in I:
            row.append(tuple((i+(j<<r))%M for r in range(n)))
        tables.append(row)
    for d in exps:
        assert gcd(d,M)==1
        p=moments(n,d)
        rows=[sum((sum(p[k] for k in z)%2)<<j for j,z in enumerate(row)) for row in tables]
        R=rank_rows(rows)
        fixed=sum(p[k] for k in I) % 2
        vals=Counter(power(x,d)^power(x+1,d) for x in range(0,M,2))
        W=sum(v%2 for v in vals.values())
        assert fixed==vals[1]%2 and W==n*R-(n-1)*fixed
        assert (R==s+1)==(W==(1<<(n-1)))
        assert W==rank(p)
        if n>3 and R<s+1:
            assert W<=(1<<(n-1))-2*n
    print(n,len(exps),'cases passed')

if __name__=='__main__':
    for n in (3,5,7,11):
        M=(1<<n)-1
        reps=[]
        for d in range(1,M):
            if gcd(d,M)==1 and min((e<<j)%M for e in (d,pow(d,-1,M)) for j in range(n))==d:
                reps.append(d)
        check(n,reps)
