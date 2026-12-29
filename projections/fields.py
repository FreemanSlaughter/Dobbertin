"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from math import gcd


def decompose(n):
    p = 2
    while p*p <= n:
        if not n%p:
            f = 1
            while not n%p:
                n //= p
                f *= p
            yield f
        p += 1 if p==2 else 2
    if n > 1:
        yield n


def mod(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length()-f.bit_length())
    return x


def irreducible(f):
    n = f.bit_length() - 1
    x = 2
    for j in range(1,n+1):
        x = mod(sum(((x>>i)&1)<<(2*i) for i in range(n)),f)
        if j<n and not n%j:
            a,b = x^2,f
            while b:
                a,b = b,mod(a,b)
            if a!=1:
                return False
    return x == 2


def parameters(m):
    q=1<<m
    h=next(t for t in range(3,1<<15,2) if irreducible(q+t))
    return [m,h,*sorted(decompose(q+1))]


if __name__=='__main__':
    for m in (32,34,36,38,42,46,48,54,62,66,78):
        print(*parameters(m),flush=True)
