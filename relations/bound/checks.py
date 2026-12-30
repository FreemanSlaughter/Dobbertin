"""Small arithmetic checks for the explicit bounds in README.md."""
from collections import Counter
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Enable Python assertions")


def representations():
    for n in range(5, 33):
        modulus = 2**n-1
        signed = [s * 2**j for s in (-1, 1) for j in range(n)]
        sums = Counter((x+y) % modulus for x in signed for y in signed)
        sums.pop(0)
        assert max(sums.values()) <= 4
    print("Signed pair multiplicity checked through n = 32")


def thresholds():
    # Upper bounds on the coefficients in the R and Jr comparisons.
    assert 169 * (1+2030) < 2**30
    assert 13**2 * 2**2030 * (1+2030) * 2**2000 < 2**4096
    assert 9 * (1+33000) * 2**1000 < 2**(33000//32)
    assert 9 * (1+33000) * 2**(1000+(33000*31+31)//32) < 2**33000
    print("Both scalar witness reductions checked")


def moments():
    # Conservative rational bounds for 1/sqrt(2), pi and exp(-2).
    x = Q(708,1000)
    low, high = Q(314,100), Q(22,7)
    exp_upper = Q(136,1000)
    assert 2*x*x > 1
    assert (1+x)/(1-x)**3 < 70 and (1+x)/(1-x)**2 < 21
    assert 40*70/low < 1023
    assert 40*21/low**2 < 96
    assert 5*(8*high)**2 < 4095
    assert 5/(1-x) < 20 and 3/(1-x) < 11
    tiny = Q(1,2**40)
    zero = 4*(1-exp_upper)*(1/high - tiny)
    assert zero > Q(109,100)
    assert zero - Q(160,2**14) - tiny > 1
    assert 4*(1/high - tiny) - 4*Q(11,64) - tiny > Q(1,2)
    assert zero - (4/low)*Q(11,64) - tiny > Q(4,5)
    assert 321*100 < 180**2 and 321*25 < 90**2
    assert 1 - Q(180,512) - tiny > Q(3,5)
    assert Q(4,5) - Q(90,512) - tiny > Q(3,5)
    print("Moment, exceptional-frequency and clipping constants checked")


def errors():
    ell = 1000
    overhead = Q(2**12*ell, 2**(ell//16)) + Q(3,2**(ell//32))
    assert overhead < Q(1,2**20)
    assert Q(1,2**11) + overhead < Q(3,5*1024)
    pair = Q(2**51*ell**4, 2**((5*ell)//48))
    triple = Q(2**58*ell**6, 2**(ell//8))
    assert pair + triple < Q(1,2)
    print("Dense and sparse error bounds checked at log2 r = 1000")


if __name__ == "__main__":
    representations()
    thresholds()
    moments()
    errors()
