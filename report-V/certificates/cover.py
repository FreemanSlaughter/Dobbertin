"""Exact interval and error estimates in the proof for n >= 1024."""
from fractions import Fraction as F
from math import gcd

centers = """
0/1  1/6  3/17 2/11 4/21 6/31 8/41 10/51
1/5 10/49 8/39 6/29 4/19 3/14 2/9   3/13
5/21 7/29 1/4  8/31 6/23 4/15 3/11  2/7
3/10 4/13 6/19 1/3  7/20 5/14 4/11  3/8
5/13 9/23 13/33 17/43 19/48 2/5 19/47 15/37
11/27 7/17 5/12 3/7 7/16 4/9 5/11 1/2
""".split()

def check():
    assert len(centers) == 48
    end = F(0)
    gaps = []
    for center in centers:
        k, ell = map(int, center.split('/'))
        assert 1 <= ell <= 51 and gcd(k, ell) == 1
        H = max(1, ell-4)
        radius = min(F(1, ell**2), (F(H, 2*ell) - F(8*ell+3, 1024))/(3*ell))
        a, b = F(k, ell) - radius, F(k, ell) + radius
        assert a < end < b
        gaps.append(end-a)
        end = b
    assert end > F(1,2)
    z = F(1,1024)
    assert 1024 >= 10*2*51
    high = (1+6*z+8*z*z)*(1+8*z)**50/(1-24*z)-1
    assert high < F(52,100)
    assert high + F(1,8) < F(645,1000)
    print("48 open intervals cover [0, 1/2]. Minimum left overlap:", min(gaps))
    print("Near-top error < 0.520. Combined error < 0.645.")

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    check()
