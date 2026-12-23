"""Compare the progression criterion against finite fields in small dimensions."""
from progression import parity
from math import gcd
from gold.check_witnesses import multiply, power, irreducible

for n in (5,7,9,11):
    M=(1<<n)-1
    p=next(u for u in range(M+2,2*M+1,2) if irreducible(u))
    for a in range(1,n):
        if gcd(a,n)!=1: continue
        d=1+(1<<a)+(1<<((2*a)%n))
        deriv=[power(x,d,p)^power(x^1,d,p) for x in range(M+1)]
        apn=len(set(deriv))==(1<<(n-1))
        passed=all(parity(n,a,k)==0 for k in range(M))
        assert passed==apn
        if n<=9:
            # Coefficients of the indicator that X is a collision direction.
            directions=set()
            for x,z in enumerate(deriv):
                for y in range(x+2,M+1):
                    if deriv[y]==z:
                        directions.add(x^y)
            tvals=[power(x,(1<<a)-1,p) for x in directions]
            coeffs=[0]*M
            for t in tvals:
                y=1
                for k in range(M):
                    coeffs[-k]^=y
                    y=multiply(y,t,p)
            assert coeffs==[parity(n,a,k) for k in range(M)]
    print('checked',n)
