"""Certify the remaining cubic powers in odd prime-power dimensions.

python3 primepowers.py jobs > jobs
python3 primepowers.py check pp.csv

Use Python 3.10+ with assertions enabled. Only the standard library is needed.
"""
from functools import cache
from math import comb, gcd, isqrt
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def covered(p, k, m):
    """Strict open interval coverage on the c/n axis, using integer arithmetic."""
    n = p*m
    items = []
    for l in range(1, min(m, 361)):
        t = gcd(l,n)
        A = 14 if t == 1 else 19
        H = 5*(n-t*A*l)
        B = 22*t*m
        b = k*l % p
        if 2*b > p:
            b -= p
        if abs(b)*B >= H:
            continue
        items.append((max(0,b)*B-H, min(0,b)*B+H, p*B*l, p*B))

    # Cover [0,1] by intervals ((lo+i*w)/z, (hi+i*w)/z) for integer i.
    # The right endpoint a/b at each step still needs covering.
    a,b = 0,1
    while a <= b:
        c,d = a,b
        for lo,hi,z,w in items:
            i = (a*z-b*lo-1)//(b*w)
            if (i*w+hi)*d > z*c:
                c,d = i*w+hi,z
        if a*d == c*b:
            return False
        a,b = c,d
    return True


@cache
def maxspan(n,l,t):
    """Largest span verified by the indicated integer Betti estimate."""
    N = n//t
    if 4*l >= N:
        return -1

    def succeeds(s):
        if t == 1:
            h = [1,3*l+2*s]
            for i in range(1,l):
                a = (3*i+3*l+2*s)*h[-1]-(2*i-2+4*l+4*s)*h[-2]
                assert a % (i+1) == 0
                h.append(a//(i+1))
            B = (3**l << (l+2*s))*sum(h[l::-2])+(l%2)-1
        else:
            j = 5*l+2*s-l//t
            B = (1 << j)*comb(j+l,l)
        return B*B < (1 << N)

    lo,hi = -1,N//4+1
    while hi-lo > 1:
        s = (lo+hi)//2
        if succeeds(s):
            lo = s
        else:
            hi = s
    return lo


def pending(n,b,c,p):
    for l in range(1, min(300, n//4)+1):
        t = gcd(l,n)
        if t == 1 and p == 3 and b == n//p:
            continue
        x,y = sorted((l*b%n,l*c%n))
        s = n-max(x,y-x,n-y)
        if s <= maxspan(n,l,t):
            return False
    return True


def positive(n,b,c):
    a,d = sorted((b,c))
    return any((s,t) in [(2,3),(1,(n-1)//2)]
               for s,t in [(a,d),(d-a,n-a),(n-d,n-d+a)])


def jobs():
    for p in range(3,61,2):
        if any(p % i == 0 for i in range(2,isqrt(p)+1)):
            continue
        cutoff = {3:10,5:6,7:5,11:4,13:4,17:4,19:4,23:3,29:3,31:3}.get(p,2)
        assert all(covered(p,k,p**(cutoff-1)) for k in range(1,(p+1)//2))
        j = 2
        while j < cutoff or p**j <= 52*p*p:
            n = p**j
            m = n//p
            if n > 256:
                if j < cutoff:
                    for k in range(1,(p+1)//2):
                        b = m*k
                        for c in range(1,n):
                            if c%p in (0,1):
                                continue
                            if pending(n,b,c,p):
                                yield p,n,b,c
                if n <= 52*p*p:
                    for b0,c0 in ((2,3),(1,(m-1)//2)):
                        for b in range(b0,n,m):
                            for c in range(c0,n,m):
                                if not positive(n,b,c) and pending(n,b,c,p):
                                    yield p,n,b,c
            j += 1


if __name__ == '__main__':
    if sys.argv[1:] == ['jobs']:
        for job in jobs():
            print(*job)
    elif len(sys.argv)==3 and sys.argv[1]=='check':
        import ppverify
        ppverify.verify(jobs(), sys.argv[2])
    else:
        raise SystemExit(__doc__)

