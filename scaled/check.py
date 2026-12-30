"""Finite evaluations of the critical derivative comparison.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from random import Random
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"residuals"))
from verify import field, TAILS

n = 13
size = 1 << n
mask = size-1
field(n, TAILS[n])
tab, log = [], {0:None}
x = 1
for j in range(mask):
    assert x not in log
    log[x] = j
    tab.append(x)
    x *= 2
    if x >= size:
        x ^= size + TAILS[n]
assert x == 1


def mul(a,b):
    return tab[(log[a]+log[b])%mask] if a and b else 0


def power(a,c):
    return tab[(log[a]*c)%mask] if a else 0


def div(a,b):
    assert b
    return mul(a,power(b,-1))


def evaluate(r,c,ell,m):
    b = r[3]
    r = r + [power(r[0],m),power(b,m)]
    d = [0]*(ell+2)
    d[ell] = 1
    for i in range(ell-1,1,-1):
        den = A = B = 0
        for flip in (0,1):
            u,v,w = (r[i+j]^flip for j in range(3))
            R = power(div(w,v),c)
            den ^= R
            A ^= div(mul(u,R),v)
            B ^= div(mul(u,R),w)
        if not den:
            return None
        d[i] = div(mul(A,d[i+1]) ^ mul(B,d[i+2]),den)
    return d[2]^d[3],d[3],mul(d[3],r[ell]^r[ell+1])^b^r[ell+1]


def main():
    rng = Random(57575)
    for ell in range(4,14):
        count = failures = 0
        for u in range(1,9):
            if gcd(u,ell)>1:
                continue
            for p in range(-15,16,2):
                for q in range(1,10,2):
                    if p==q or gcd(p,q)>1:
                        continue
                    c = p*pow(q,-1,mask)%mask
                    success = False
                    for _ in range(32):
                        r = [rng.randrange(2,size) for _ in range(ell)]
                        r[1] = r[2] = r[3]
                        out = evaluate(r,c,ell,1<<u)
                        if not out or not all(out[:2]):
                            continue
                        if ell==4 and p==-q:
                            assert out[2]==0
                            failures+=1
                        elif not out[2]:
                            continue
                        success = True
                        break
                    assert success, (ell,u,p,q)
                    count+=1
        print(ell,count,failures)


if __name__ == "__main__":
    main()
