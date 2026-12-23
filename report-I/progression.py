"""Coefficient test for equally spaced triples. Python 3.10+, no dependencies.
Run with n a [k_limit]. Finding an odd coefficient proves non-APN.
If k_limit is omitted the search stops at 64. A partial zero test is inconclusive.
"""
import sys
from math import gcd


def parity(n,a,k):
    if not (n >= 5 and n%2 and 0 < a < n and gcd(a,n)==1):
        raise ValueError('Require odd n >= 5 and a coprime to n with 0<a<n')
    M=(1<<n)-1
    s=1<<a
    e=-pow(s-1,-1,M)%M
    bits=[(1<<i, (s<<i)%M, (e<<i)%M, ((1+s-e)<<i)%M) for i in range(n)]
    result=0
    for u,ui,w,_ in bits:
        for vj,v,_,z in bits:
            c=(u+ui+vj+v)%M
            for offset in (u+v,u+z,w+v,w+z):
                result ^= not (c & ((k-offset)%M))
    return result


if __name__=='__main__':
    n,a=map(int,sys.argv[1:3])
    M=(1<<n)-1
    bound=min(M-1,int(sys.argv[3]) if len(sys.argv)>3 else 64)
    for k in range(0,bound+1):
        if parity(n,a,k):
            print(f'Non-APN, odd parity for k={k}')
            break
    else:
        print('APN' if bound==M-1 else 'Inconclusive, try a larger limit')
