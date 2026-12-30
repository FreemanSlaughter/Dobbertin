"""Check the finite norm cases at relative degree eight.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'gold-cycles'))
from audit import standard, upper_root


def test(m,b):
    N,n = 4*m,8*m
    Q,H = 1<<N, (1<<m)-1
    if gcd(b,n)>1:
        assert Q >= 4*H*H*(H-1)
        return 'full-line'
    if b==N-1:
        return 'traces' if m>=9 else ''
    u = min(b,N-b)
    assert 0 < 2*u < N and gcd(u,N)==1
    assert b<N//2 or u>1
    if Q >= (4*(1<<u)*H)**2:
        return 'half-line'
    y = isqrt(Q)
    assert y*y==Q
    S = 1<<(N-2*u)
    if Q > 8 + y*(H-1)*(16*S+5):
        return 'order-2'
    for l,C in ((3,41),(4,231),(5,1289)):
        for p in range(1,l):
            if gcd(p,l)!=1:
                continue
            delta = abs(l*u-p*N)
            if not 0 < (l-1)*delta < N:
                continue
            S = 1<<delta
            if Q > 8+y*(H-1)*(4**l*S + 9**l + C*(1+upper_root(Q,2*l))):
                return f'order-{l}'
    return ''


def main():
    stats = Counter()
    total = 0
    for m in range(2,33):
        N,n = 4*m,8*m
        Q,H = 1<<N, (1<<m)-1
        E = (Q-1)//H
        pending = []
        for b in range(N+1):
            done = test(m,b)
            if done:
                stats[done] += 1
            else:
                stats['restrict'] += 1
                pending.append(b)
        if not pending:
            continue
        assert m<=17
        F = standard(N)
        for b in pending:
            d = (1<<b)+1
            shifts = set()
            for z in F:
                if (z-d)%E==0:
                    shifts.add(((z-d)//E)*pow(2,-1,H)%H)
            assert shifts.issubset({0}), (m,b,shifts)
        print('restriction m N exponents b',m,N,len(F),*pending)
        total += (H-1)*len(pending)
    for k,z in sorted(stats.items()):
        print('pairs',k,z)
    print('shifts excluded by restriction',total)


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    main()
