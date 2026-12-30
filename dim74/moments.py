"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from itertools import combinations
from math import gcd


def moment(m,e,t,k):
    q=1<<m
    M,N=q-1,q+1
    W=M-(e*k%M)
    bit=0
    u=k
    while u:
        if 2*u>k:
            a=((W-t*(2*u-k))*(N//2+1))%N
            bit^=int((a&W)==a)
        u=(u-1)&k
    return bit


def base(m,e,k):
    M=(1<<m)-1
    bit=0
    u=k
    while u:
        if 2*u>k:
            a=u*e%M or M
            b=((k-u)*e%M or M) if u<k else 0
            bit^=int((a|b)==M and (a&b)!=M)
        u=(u-1)&k
    return bit


def find(m,e,t):
    for weight in range(1,7):
        for idx in combinations(range(1,m),weight-1):
            k=1+sum(1<<i for i in idx)
            if moment(m,e,t,k)!=base(m,e,k):
                return k
    return None


if __name__=='__main__':
    for e,t in [(5,9),(1+(1<<18),45812897109)]:
        k=find(37,e,t)
        print(e,t,k,flush=True)
