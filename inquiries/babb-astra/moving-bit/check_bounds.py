"""Check rational inequalities in all-degrees.tex without floating point."""
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise SystemExit("Run without -O")

# Integer range. Both terms decrease with D for D >= 50.
assert F(1, 2) + F(10, 2**38) < 1
assert F('0.22') + F(1, 72) < F('0.24')
A = F('3.32')
assert 2**A.numerator < 10**A.denominator
assert 18*A > 50
assert 2**338 <= 26**72 < 2**339

# Upper bounds after the substitution x = 1/(8(m+2)).
assert F(16, 7)**5 < 2**6
assert F(80, 39)**80 < 2**83


def ratio(j, c, multiplier):
    return (4*j + (F('2.4')*j + 2)/A)/multiplier + F('4.15')*c


right = F('0.22')
for j, c, bound in [(4, '0.170', '0.977'), (3, '0.190', '0.994'),
                    (2, '0.207', '0.999')]:
    c = F(c)
    assert (1-c)/j <= right
    right = (1+c)/j
    assert c + F(j, 72) < F('0.24')
    value = ratio(j, c, 72)
    assert value < F(bound) < 1
    print(f'j={j}, upper bound {value}')
assert right >= F(1, 2)
assert ratio(2, F('0.170'), 36) < F('0.985')

# Equal row degrees D give B_p = p+1+D^p sum_i binom(p+i-1,i)(D-1)^i.
# Compute the coefficient list of the latter sum, in ascending order.
for p, expected in [(2, [2,-4,3]), (3, [-6,21,-24,10])]:
    coeffs = [sum(comb(p+i-1, i)*comb(i,k)*(-1)**(i-k)
                  for i in range(k,p+1)) for k in range(p+1)]
    assert coeffs == expected
    # (3 D^4)^2 < 2^(16A) and (10 D^6)^2 < 2^(24A)
    # use D < 2^(2A-1).
    assert coeffs[-1]**2 < 2**(4*p)
print('All arc, subfield and size inequalities passed.')
