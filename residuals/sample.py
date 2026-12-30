"""Independent enumeration of the cubic residual families.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from itertools import combinations, product
from math import gcd

if not __debug__:
    raise SystemExit("Use Python with assertions enabled.")


def mul(p,q):
    a,b,c = p
    d,e,f = q
    return a*d+2*(b*f+c*e), a*e+b*d+2*c*f, a*f+b*e+c*d


def norm(a,b,c):
    return a**3+2*b**3+4*c**3-6*a*b*c


def reduced(p,q):
    a,b,c = q
    top = mul(p,(a*a-2*b*c, 2*c*c-a*b, b*b-a*c))
    bot = norm(*q)
    g = gcd(bot,*top)*(-1 if bot<0 else 1)
    return tuple(z//g for z in (*top,bot))


def two(t):
    # The input bounds keep all finite valuations strictly below 100.
    return (t & -t) if t else (1 << 100)


def standard(key):
    a,b,c,d = key
    if d != 1:
        return False
    j = min(i+3*(two(v).bit_length()-1) for i,v in enumerate((a-1,b,c)))
    gold,kasami = [1,0,0], [1,0,0]
    gold[j%3] += 1 << (j//3)
    kasami[j%3] -= 1 << (j//3)
    kasami[(2*j)%3] += 1 << ((2*j)//3)
    return [a,b,c] in (gold,kasami)


def obstruction(R,Y):
    """Use Y=Q/(P-Q) directly to test the rows on all translates."""
    a,b,c,d = R
    assert d>0 and d%2 and a%2 and (b or c)
    u,b,c = map(two,(a-d,b,c))
    e,h = min(b,2*c*c),min(2*c,2*b*b)
    short = u < e*h
    k = u if short else 1
    r,y,x,D = Y
    q0,q1 = (r,y,x),(2*x,r,y)
    q2,p2 = (2*y,2*x,r),(2*y,2*x,r+D)
    # All character rows have common denominator D.
    rows = []
    link_zero = failures = 0
    for qi,qj,direct,first in ((q0,q1,b,c),(q1,q0,2*c,b)):
        if direct < 2*first*first:
            v,T = direct,qj
        else:
            v = first
            T,alt = (q2,p2) if direct > 2*first*first else (p2,q2)
            extra = tuple(a-2*first*z for a,z in zip(alt,qj))
            rows.append(extra)
            link_zero += extra[2]==0
        delta = tuple(v*t-k*z for t,z in zip(T,qi))
        failures += delta[2]==0
        rows.extend((delta,tuple((u-1)*z for z in qi) if short else T))
    odd = D//two(D)
    if not any(g==0 and a%odd==0 and b%odd==0 for a,b,g in rows):
        return None
    if not all((x,y,r,r+D)):
        return 'zero'
    if link_zero:
        return 'link'
    if short:
        return 'double' if failures==2 else None
    return 'whole' if failures else None


def bound(p,q):
    def matrix(a,b,c):
        return [(a,b,c),(2*c,a,b),(2*b,2*c,a)]

    def determinant(rows):
        (a,b,c),(d,e,f),(g,h,i) = rows
        return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)

    minors = [abs(determinant(S)) for S in combinations(matrix(*p)+matrix(*q),3)]
    assert gcd(*minors)==1
    # Reversal of the lexicographic order pairs complementary triples.
    return sum(x*y for x,y in zip(minors[:10],reversed(minors)))


def box(B):
    return product(range(1,B+1,2),range(-B,B+1),range(-B,B+1))


def raw():
    for j in range(1,19):
        step = [0,0,0]
        step[j%3] = 1 << (j//3)
        for q in box(24):
            if j>13 or max(map(abs,q))>13:
                yield 'D', q, tuple(step)
    for k in (1,2):
        for plus in (False,True):
            for u,v in product(range(1,40,2),range(-39,40)):
                if two(v) != 1 << (2*k-1+plus):
                    continue
                for a in range(2*k+plus,2*k+plus+3):
                    if plus:
                        q = (u,0,v)
                        step = (1 << (a+k+1),0,-(1 << a))
                    else:
                        q = (u,v,0)
                        step = (-(1 << (a+k)),1 << a,0)
                    if gcd(norm(*q),norm(*step))==1:
                        yield ('P' if plus else 'M')+str(k), q, step


def cases():
    cutoff = max(abs(norm(*z)) for z in box(8))
    assert cutoff==5417
    seen = set()
    for group,q,step in raw():
        p = tuple(a+b for a,b in zip(q,step))
        np,nq = abs(norm(*p)),abs(norm(*q))
        if max(np,nq)<=cutoff:
            continue
        a,b = reduced(p,q), reduced(q,p)
        key = min(a,b)
        if key in seen or not any(a[1:3]) or standard(a) or standard(b):
            continue
        Y = reduced(q,step)
        reason = obstruction(a,Y)
        if not reason:
            continue
        W = bound(p,q)
        if W>10**11:
            continue
        assert gcd(nq,norm(*step))==1
        r,y,x,D = Y
        reverse = (-r-D,-y,-x,D)
        assert obstruction(b,reverse)==reason
        if group=='D':
            assert two(D)==D
        else:
            assert two(D)!=D and reason=='double'
            assert y*x and (y==2**int(group[1])*x if group[0]=='M'
                            else x==2**int(group[1])*y)
        seen.add(key)
        yield group,p,q,reason,W


def sample():
    rows = list(cases())
    totals = Counter((g,z) for g,p,q,z,W in rows)
    assert totals=={('D','zero'):11842,('D','link'):1625,('D','whole'):581,
                    ('D','double'):1848,('M1','double'):548,('M2','double'):93,
                    ('P1','double'):149}
    assert len(rows)==16686
    print('Groups and obstructions',sorted(totals.items()))
    print('Distinct classes',len(rows),'maximum threshold',max(z[-1] for z in rows))
    return rows


if __name__=='__main__':
    sample()
