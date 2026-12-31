from itertools import product
from math import gcd

def mult(x,y):
    z=0
    for i,j,k in product(range(2),repeat=3):
        if (x>>(2*i+j)&1) and (y>>(2*j+k)&1):z ^= 1<<(2*i+k)
    return z
def tr(x):return (x^x>>3)&1
def conjugate(a):
    gl={x:y for x,y in product(range(16),repeat=2) if mult(x,y)==9}
    return min(tuple(mult(mult(x,c),y) for c in a) for x,y in gl.items())
def span(S):
    piv={}
    for x in S:
        while x:
            i=x.bit_length()
            if i in piv:x^=piv[i]
            else:piv[i]=x;break
    return list(piv.values())
def alg(a):
    T={9}
    while True:
        S=T|{mult(x,c) for x in T for c in a}
        if S==T:return T
        T=S
def irreducible(a):return len(span(alg(a)))==4
pairs=[a for a in product(range(16),repeat=2) if irreducible(a)]
reps=sorted({conjugate(a) for a in pairs})
print(len(pairs),len(reps))
def period(a):
    T={9};lens=[]
    for i in range(1,100):
        T={mult(x,c) for x in T for c in a}
        if any(map(tr,T)): lens.append(i)
    return gcd(*lens)
periods=list(map(period,reps))
print(periods)
def moments(c,S):
    return [sum(mult((x>>(4*i))&15,a)<<(4*i) for i,a in enumerate(c)) for x in S]
def rings(wordlength):
    return sum(4//gcd(p,wordlength) for p in periods)
S=[sum(9<<(4*i) for i in range(len(reps)))]
base=[]
for n in range(300):
    if n>=80:assert len(S)==rings(2)
    base.append(S)
    S=span(sum([moments(x, S) for x in zip(*reps)], []))
for t in range(1,40):
    for r in range(t):
        A=span([x for i in range(r,len(base),t) for x in base[i]])
        assert len(A)==rings(t)
print('simultaneous spans verified')
