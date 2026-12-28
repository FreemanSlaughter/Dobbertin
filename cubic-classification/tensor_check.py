"""Check the repeated-residue cases from the output of tensor_eval.cpp.

Usage: python3 tensor_check.py semiprime_gaps.csv evaluated.csv
"""
from collections import defaultdict
from functools import lru_cache
import csv
import sys

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def rem(f,g):
    while f.bit_length() >= g.bit_length():
        f ^= g << (f.bit_length()-g.bit_length())
    return f


@lru_cache(None)
def gcd(f,g):
    while g:
        f,g = g,rem(f,g)
    return f


def degree15():
    mod = (1<<15)|3
    def mul(a,b):
        z=0
        while b:
            z ^= a<<((b&-b).bit_length()-1)
            b &= b-1
        return rem(z,mod)
    def square_power(z,t):
        for _ in range(t):
            z = mul(z,z)
        return z
    assert square_power(2,15)==2
    for t in (3,5):
        assert gcd(square_power(2,t)^2,mod)==1
    def power(z):
        return mul(z,mul(square_power(z,5),square_power(z,12)))
    assert power(94)^power(95)==power(2)^power(3)==5693


def table(name):
    data = defaultdict(list)
    count = 0
    with open(name) as inp:
        for row in csv.reader(inp):
            n,f,seed,poly,*entries = row
            n,P = int(n),int(poly,16)
            assert P.bit_length()==n+1 and gcd(P,12)==12
            for item in entries:
                step,s = item.split(':')
                step=int(step)
                assert 2<=step<n and len(s)==5 and set(s)<={'0','1'}
                e,j,v,w,t=map(int,s)
                assert e==((P>>2)&1)
                assert t==sum((P>>i)&1 for i in range(1,n+1,2))%2
                data[n,step].append((P,j,v,w))
                count+=1
    return data,count


def covered(data,p,i,q,j):
    for P,J,V,W in data[p,i]:
        for R,L,Z,U in data[q,j]:
            if J==L and V*U==W*Z and gcd(R,P)==12:
                return True
    return False


def main():
    data,count=table(sys.argv[2])
    degree15()
    checked = direct = largest = 0
    with open(sys.argv[1]) as inp:
        src=csv.reader(inp)
        assert next(src)==['p','q','n','b','c','repeated_p','repeated_q']
        for row in src:
            p,q,n,b,c,r,s=map(int,row)
            if (r,s)!=(1,1):
                continue
            assert n==p*q and p<q
            support=[0,b,c]
            # The two repeated pairs share exactly one index.
            common=[i for i in support if all(sum((j-i)%k==0 for j in support)==2
                                              for k in (p,q))]
            assert len(common)==1
            z=common[0]
            B,C=sorted(((j-z)%n for j in support if j!=z),key=lambda j:j%q)
            assert B%q==0 and C%p==0 and B%p>=2 and C%q>=2
            if (n,B,C)==(15,5,12):
                direct+=1
            else:
                assert covered(data,p,B%p,q,C%q),row
                checked+=1
            largest=max(largest,n)
    print('Component records',count)
    print('Tensor exclusions',checked)
    print('Direct exclusions',direct)
    print('Total',checked+direct,'largest degree',largest)
    assert direct==1


if __name__=='__main__':
    main()
