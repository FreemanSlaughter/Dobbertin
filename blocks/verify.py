"""Finite part of the different inequality in Two moving blocks."""
from math import gcd
def margin(a,b):
    d = gcd(a,b)
    r = gcd(a-1,b)
    E = (a-1) & -(a-1)
    m = min(a,b)
    W = gcd(a*r,b*b)-d-r+1
    upper = (-a*a + E*(a+b)-1 + (d-1)*(E*m-1)
             + (d-1)*(E*b-2) + (r-1)*E*a + W*E*m)
    return a**3 + E*b**3 - 3*d + 2 - 3*upper
if __name__ == '__main__':
    odds = range(3,256,2)
    least = min((margin(a,b),a,b) for a in odds for b in odds)
    if least[0] <= 0:
        raise ValueError(least)
    print('Checked',len(odds)**2,'ordered pairs. Minimum margin and coefficients',least)
