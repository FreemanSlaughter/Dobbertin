"""Walsh profile and exact MacWilliams checks. Run with python3 and assertions.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import isqrt
import sys


def histogram(n):
    s = 1 << ((n - 1)//2)
    q = 1 << n
    T = n-2 if s % n == n-1 else 2-n
    h = q//2
    A = (T*T-1)*(T*T-3)//3
    N3 = (h-A)//16
    N1 = h-1-N3
    N2 = q//2-(h+8*N3+T*T-1)//4
    D3 = n*(N3 % 2)
    D2 = s-(T**3-T)//6-4*D3
    D1 = (T**3-4*T)//3+5*D3
    counts = {T: 1, 0: q-h-N2}
    for j, (N, D) in enumerate([(N1,D1), (N2,D2), (N3,D3)], 1):
        assert (N-D) % 2 == 0
        counts[j] = (N+D)//2
        counts[-j] = (N-D)//2
    assert s*T % n == 2
    assert all(num >= 0 and num % n == (z in (0,T)) for z,num in counts.items())
    assert sum(num for z,num in counts.items() if z % 2) == h
    assert [sum(z**j*num for z,num in counts.items()) for j in range(5)] == [
        q,2*s,2*q,8*s,8*q]
    return counts


def macwilliams(n, counts, full):
    q = 1 << n
    M = q-1
    s = 1 << ((n-1)//2)
    B = {0: 1}
    for z,num in counts.items():
        w = (q-z*s)//2
        assert 0 < w <= M and w % 2 == 0
        B[w] = M*(num+(z == 0))
    assert sum(B.values()) == q*q
    # Binary Krawtchouk recurrence, with K_{-1}=0, K_0=1.
    prev, cur = [0]*len(B), [1]*len(B)
    limit = M//2 if full else 64
    for j in range(1,limit+1):
        prev, cur = cur, [((M-2*w)*u-(M-j+2)*v)//j
                          for w,u,v in zip(B,cur,prev)]
        numerator = sum(num*k for num,k in zip(B.values(),cur))
        assert numerator % (q*q) == 0
        assert (numerator == 0) if j < 5 else (numerator > 0)
    print("n =", n, "MacWilliams checks through weight", limit)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    for n in (7,11,13):
        t = n-2
        assert (t*t-1)*(t*t-3)//3 > 2**(n-1)
    primes = [n for n in range(17,252) if all(n%i for i in range(2,isqrt(n)+1))]
    for n in primes:
        counts = histogram(n)
        if n == 17:
            print("n = 17 normalized profile", sorted(counts.items()))
        if n <= 31:
            macwilliams(n, counts, n == 17 and "--full" in sys.argv)
    print(len(primes), "prime dimensions with valid formal counts through", max(primes))
