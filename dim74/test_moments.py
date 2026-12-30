"""Check the binary power-sum rule by direct evaluation in quadratic extensions.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from moments import moment, base


def check(m,tail):
    q=1<<m
    n=q*q-1
    x=1
    powers=[]
    for i in range(n):
        powers.append(x)
        x<<=1
        if x>n:
            x^=n+1+tail
    assert x==1 and set(powers)==set(range(1,n+1))
    logs={v:j for j,v in enumerate(powers)}
    def power(z,d):
        return powers[d*logs[z]%n] if z else 0
    first=[x for x in range(0,n,2) if x^power(x,q)==0]
    second=[x for x in range(0,n,2) if x^power(x,q)==1]
    assert len(first)==len(second)==q//2
    count=0
    for d in range(1,n+1):
        p=[[power(x,d)^power(x+1,d) for x in half] for half in (first,second)]
        good=True
        for k in range(1,q-1):
            bits=[base(m,d%(q-1),k),moment(m,d%(q-1),d%(q+1),k)]
            for row,bit in zip(p,bits):
                for a in row:
                    bit^=power(a,k)
                assert not bit,(m,d,k)
            good&=bits[0]==bits[1]
        if gcd(d,n)==3:
            assert good==(len(set(p[0]+p[1]))==q)
            count+=good
    print('m',m,'exponents',n,'partitions with gcd 3',count)


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    for m,tail in [(2,3),(3,3),(4,29),(5,9),(6,83)]:
        check(m,tail)
