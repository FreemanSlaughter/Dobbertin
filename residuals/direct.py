"""Check the two direct normal forms, independently of the input presentations.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from sample import two, reduced, cases
from collections import Counter


def direct_form(key):
    A,B,C,d = key
    m,b,c = map(two,(A-d,B,C))
    if b>=2*c*c or c>=b*b:
        return None
    assert m<2*b*c and m*m==2*b*c
    exponent = b.bit_length()-m.bit_length()
    if exponent>=0:
        k = exponent
        a = m.bit_length()-k-2
        assert a>=2*k+1
        D = (1 << (a+k+1),0,-(1 << a))
        u,z,v,g = reduced(tuple(i*d for i in D),(A-d,B,C))
        Q = (u,z,v)
        assert two(v)==1 << (2*k)
    else:
        k = -exponent
        a = m.bit_length()-k-1
        assert a>=2*k
        D = (-(1 << (a+k)),1 << a,0)
        u,v,z,g = reduced(tuple(i*d for i in D),(A-d,B,C))
        Q = (u,v,z)
        assert two(v)==1 << (2*k-1)
    assert g==1 and z==0 and u%2
    P = tuple(a+b for a,b in zip(Q,D))
    assert reduced(P,Q)==key
    return exponent


if __name__=='__main__':
    counter = Counter()
    for group,p,q,reason,W in cases():
        if reason!='double':
            continue
        e = direct_form(reduced(p,q))
        assert e==direct_form(reduced(q,p))
        if e is not None:
            counter[e]+=1
    assert sum(counter.values())==2373
    print('Strictly direct cases by exponent of the dyadic ratio',sorted(counter.items()))
