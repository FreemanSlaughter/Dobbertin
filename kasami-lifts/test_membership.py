"""Check the matrix criterion directly on small Kasami powers.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd

def check(m, tail):
    q=1<<m
    def multiply(a,b):
        z=0
        while b:
            if b&1:
                z^=a
            a<<=1
            if a>=q:
                a^=q+tail
            b>>=1
        return z
    def power(z,n):
        x=1
        while n:
            if n&1:
                x=multiply(x,z)
            n>>=1
            z=multiply(z,z)
        return x
    assert all(power(z,q-1)==1 for z in range(1,q))

    for ell in range(1,m):
        if gcd(ell,m)!=1:
            continue
        s=1<<ell
        e=(s*s-s+1)%(q-1) or q-1
        def image(k):
            powers=[power(z,k) for z in range(q)]
            return {powers[i]^powers[i+1] for i in range(0,q,2)}
        def member(b):
            if b==1:
                return True
            a=b^1
            u,v,w,z=1,0,0,1
            for _ in range(m):
                u,v,w,z=multiply(a,u^w),multiply(a,v^z),u,v
                a=power(a,s)
            assert multiply(u,z)^multiply(v,w)==1
            assert u^z in (0,1)
            return (u==z and (u,v,w,z)!=(1,0,0,1))==bool(m%2)
        found={b for b in range(q) if member(b)}
        assert len(found)==q//2 and found==image(e)
        assert (0 in found)==(m%2==0)
        if m%2:
            f=pow(e,-1,q-1)
            assert image(f)=={b for b in range(1,q) if power(b,q-1-e) in found}
    print(f'm={m} passed')

for m,tail in enumerate([7, 11, 19, 37, 67, 131, 283, 529, 1033],2):
    check(m,tail^(1<<m))
