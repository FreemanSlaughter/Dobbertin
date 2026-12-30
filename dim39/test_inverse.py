"""Small-field checks of the intersection and collision theorems.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from math import gcd


def field(n):
    q = 1 << n
    for low in range(1, q, 2):
        seq = []
        x = 1
        for _ in range(q-1):
            seq.append(x)
            x <<= 1
            if x >= q:
                x ^= q + low
        if x == 1 and len(set(seq)) == q-1:
            logs = [0]*q
            for i,t in enumerate(seq):
                logs[t] = i
            return seq, logs
    raise ValueError(n)


def check(n):
    q, M = 1 << n, (1 << n)-1
    E,L = field(n)
    def div(a,b):
        assert b
        return E[(L[a]-L[b])%M] if a else 0
    def power(a,d):
        return E[L[a]*d%M] if a else 0
    def inv(a):
        return div(1,a)
    curves = powers = 0
    for h in range(1,M+1):
        if M%h:
            continue
        H=set(E[::h])
        W={w^inv(w) for w in H if w!=1}
        assert 2*len(W)+1 == len(H)
        I=Counter(div(u,v) for u in W for v in W if u!=v)
        images=[power(y,h) for y in range(q)]
        freq=Counter(images)
        for a in range(2,q):
            r=power(a,2)
            count=freq[a]  # Y at infinity
            for s in images:
                if s==a:   # Z at infinity
                    count+=1
                else:
                    t=div(1^(E[(L[a]+L[s])%M] if s else 0),s^a)
                    count+=freq[t]
            assert count==h*h*(1+4*I[r])+4*h*(r in H)
            assert (count-q-1)**2<=4*(h-1)**4*q
            curves+=1
        xs=[div(w,w^1) for w in H if w!=1 and w<inv(w)]
        for d in range(1,M+1):
            if (d+1)%len(H):
                continue
            hist=Counter(power(x,d)^power(x^1,d) for x in xs)
            C=sum(v*(v-1)//2 for v in hist.values())
            g=gcd(M,d-1)
            assert 2*C==sum(I[r] for r in E[::M//g] if r!=1)
            assert (8*h*h*C-(g-1)*(q+1-h*h))**2<=4*(g-1)**2*(h-1)**4*q
            powers+=1
    print("dimension",n,"curves",curves,"powers with subgroup",powers)
    return curves,powers


if __name__=='__main__':
    totals=list(map(sum,zip(*(check(n) for n in range(2,11)))))
    print("totals",*totals)
