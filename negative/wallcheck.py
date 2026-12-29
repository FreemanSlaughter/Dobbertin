#!/usr/bin/env python3
"""Integer checks for the two specializations of the negative-ratio proof.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""

from itertools import product
from math import gcd
from verify import det, sign

if not __debug__:
    raise SystemExit("Use Python with assertions enabled")


def test(a,b,c,d,minus=False):
    A,C = a*a-2*b*b,c*c-2*d*d
    E,D = a*c-2*b*d,a*d-b*c
    g,h = gcd(a,b),gcd(c,d)
    if not D or gcd(A,C,E,D) != 1 or sign(a,b)*sign(c,d)>=0 or (A*C<0)!=minus:
        return False
    if not minus and (g*h == 1 or (A*C == (g*h)**2 and g%(abs(E)//(g*h))==0)):
        return False
    # |Pbar Q| > |P Qbar| is equivalent to E*D > 0.
    if E*D < 0:
        return False
    e = abs(E)
    assert e*e > A*C
    A0,C0 = A//(g*g),C//(h*h)
    assert gcd(e//g,abs(A0))==1
    if minus:
        assert 2*D**2 > abs(A*C)
        assert gcd(abs(A*C),2*D**2)==(g*h)**2
        assert (abs(A*C)+2*D**2)%2
    elif abs(A0)==1:
        assert 2*(h*abs(A)+h*e) < A*C+e*e
        assert gcd(A0*C0,e//(g*h))==1
    # Flip the first embedding so P has negative sign if needed.
    rows = [(a,b),(2*b,a),(c,d),(2*d,c)]
    j,i = sorted((0,1),key=lambda v: -sign(rows[v][0],-rows[v][1]))
    k,l = sorted((2,3),key=lambda v: -sign(rows[v][0],-rows[v][1]))
    for side in range(2):
        if minus:
            parts=[abs(det(rows[i],rows[l])),abs(det(rows[j],rows[k]))]
            assert sorted(parts)==[abs(D),2*abs(D)]
            assert abs(det(rows[i],rows[k]))==e
            assert gcd(e,2*D)==g*h
        else:
            assert abs(det(rows[i],rows[l]))==e
            assert abs(det(rows[j],rows[k]))==e
            assert gcd(e,det(rows[i],rows[k]))==g*h
            assert gcd(abs(det(rows[i],rows[k])),e,C)==h
        # Give j valuation -1 and the remaining three valuation zero.
        # Check both strict and tied rows by Cramer's rule.
        for pair,expected in [((j,i),[0,0,1,1]), ((j,k),[0,1,0,1])]:
            v,w = pair
            den = det(rows[v],rows[w])
            vals = [-det(rows[z],rows[w])*den + (z==j)*den*den
                    for z in (j,i,k,l)]
            assert vals[0] == 0
            assert all((r>0)-(r<0)==u for r,u in zip(vals[1:],expected[1:]))
        j,i,k,l = i,j,l,k
    return True


if __name__ == '__main__':
    odd, all_values = range(-15,16,2),range(-15,16)
    n=sum(test(*t) for t in product(odd,all_values,odd,all_values))
    print('Both specialization checks passed on',n,'oriented tuples beyond content one.')

    m=sum(test(*t,minus=True) for t in product(odd,all_values,odd,all_values))
    assert (n,m)==(11194,26260)
    print('Checked the two specializations for',m,'oriented tuples with negative norm product.')
