"""Checks of the weight and elimination identities for two shifts.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd


def check(ell, u, v):
    m = 1 << u
    # Approximate m^(1/(ell-1)) by integer weights, then verify all
    # the required inequalities exactly. The first equality is imposed.
    scale = 10**8
    w = [scale] + [round(scale * m**(max(1, j-1)/(ell-1))) for j in range(1, ell)]
    w += [m*x for x in w] + [m*m*w[0]]
    a = [v*w[j]-w[j+2] for j in range(ell)]
    b = [v*w[j]-w[j+1] for j in range(2*ell)]
    assert min(a+b)>0
    assert all(a[i] <= b[i+j] for i in range(ell) for j in range(ell))
    assert {(i, j) for i in range(ell) for j in range(ell) if a[i] == b[i+j]} == {(0, 0), (1, 1)}

    # Compute exponents in the independent formal symbols A_i, U=1+y,
    # W=1+y^v. Elimination should give the claimed monomial in y,U,W.
    d = ell//2
    B = v**d
    for pos in range(ell+2):
        def x(i):
            return m**(i//ell) * (pos == i % ell)
        U, W = int(pos==ell), int(pos==ell+1)
        p = [v*x(i)-x(i+2) for i in range(ell)]
        p[0] += U
        p[1] += W
        y = x(2)-x(1)
        E, O = 0, 0
        for i in range(0, ell, 2):
            E = v*E + p[i]
        for i in range(1, ell, 2):
            O = v*O + p[i]
        if not ell % 2:
            V, N = B//v, B-m
            assert gcd(N,V)==1 and V>m and min(m,v)>1
            assert E == N*x(0)+V*U
            assert O == N*x(1)+V*W
            assert v*E - N*p[0] - O == N*y + m*U - V*W
            assert N == (V-m)+(v-1)*V and N-min(m,v)>=2
        else:
            g = gcd(v-1,m-1)
            L, c, D = (B-m)//g, (v-1)//g, (v*B*B-m*m)//g
            a0, b0 = v*(B-m), v*B-m
            assert gcd(a0,b0)==g and gcd(c,L)==1
            assert E == a0*x(0)+(B-m)*U+m*(p[0]+y)
            assert O == b0*x(0)+B*U+(B//v)*W-B*(p[0]+y)
            assert (b0//g)*E-(a0//g)*O-D*p[0] == D*y - m*L*U - B*L*W
            i, j, k = m*B*c, (m+B)*L, B*L
            assert gcd(i,j,k)==1 and i+j+(v-1)*k==D
            assert not i%2 and j%2 and k%2 and j>k


if __name__ == '__main__':
    for ell in range(3,17):
        tests = 0
        for u in range(1,13):
            if gcd(u,ell)!=1:
                continue
            for v in sorted({*range(3,80,2), (1 << u) + 1, (2 << u) - 1}):
                if v**((ell-1)//2) > 1<<u:
                    check(ell,u,v)
                    tests += 1
        print(ell,tests)
