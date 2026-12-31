"""Generate the small lattice witnesses printed to standard output."""

from math import gcd

print("H,n,t,h,r")
for H in (6, 8, 12, 16, 32, 62, 126, 254):
    X = 1536 * H**4
    n = (X**27).bit_length()
    while any(n % p == 0 for p in range(2, n)):
        n += 1
    for t in range(n):

        def nearest(multiple, t=t, n=n):
            return (multiple * t + n // 2) % n - n // 2

        if min(1 << abs(nearest(j)) for j in (1, 2)) < X**4:
            continue
        for h in range(3, n):
            r = nearest(h)
            if gcd(h, r) > 1 or 1 << abs(r) >= X**4:
                continue
            if X ** (8 * h) << (56 + 25 * abs(r)) < 1 << (4 * n):
                print(H, n, t, h, r, sep=",")
                break
        else:
            raise RuntimeError((H, n, t))
