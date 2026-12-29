"""Exact finite checks for the elementary prime interval lemma."""
from array import array
from fractions import Fraction
from math import isqrt, prod

BOUND = 1 << 17
# endpoint, scale, period, positive and negative denominator multisets, target
WEIGHTS = (
    (9, 36, 2520, (4, 18, 24, 40, 60, 84, 126, 140, 360, 504, 2520),
     (8, 9, 12, 20, 42, 72, 120, 180), Fraction(311, 50)),
    (8, 8, 120, (1, 4, 6, 10, 15, 24, 60, 120), (2, 2, 3, 5, 12, 30),
     Fraction(23, 5))
)


def verify_weights():
    for k, scale, period, pos, neg, lower in WEIGHTS:
        weights = [(d, 1) for d in pos] + [(d, -1) for d in neg]
        assert all(period % d == 0 for d, _ in weights)
        assert sum(Fraction(c, d) for d, c in weights) == 0
        assert scale % k == scale % 4 == 0
        for j in range(period):
            value = sum(c * (j // d) for d, c in weights)
            assert value <= int(scale // k <= j < scale // 4)
        # -scale sum(c_d log_2(d)/d) > lower.
        mul = period * lower.denominator
        assert prod(d**(scale*mul//d) for d in neg) > (
            (1 << int(mul*lower)) * prod(d**(scale*mul//d) for d in pos))
        assert lower - Fraction(2*scale, period) >= 2*(k-6)+Fraction(19,100)
        print("Verified period", period, "and strict lower bound", lower)


def verify_intervals():
    end = 9*(BOUND-1)
    prime = bytearray([1]) * (end+1)
    prime[0:2] = b'\0\0'
    for p in range(2, isqrt(end)+1):
        if prime[p]:
            prime[p*p::p] = bytes((end-p*p)//p + 1)
    sums = array('I', [0])
    for j in range(1, end+1):
        inc = (j**32).bit_length()-1 if prime[j] else 0
        sums.append(sums[-1]+inc)
    for k, factor, offset in [(9, 6, 3), (8, 4, 2)]:
        margin, t = min((sums[k*a]-sums[4*a]-32*(factor*a-offset), a)
                        for a in range(2, BOUND))
        assert margin > 0
        print('Checked', BOUND-2, f'intervals (4a,{k}a]. Minimum lower margin',
              f'{margin}/32 at a={t}.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify_weights()
    verify_intervals()
