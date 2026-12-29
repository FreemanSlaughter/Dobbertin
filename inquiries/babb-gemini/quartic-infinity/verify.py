#!/usr/bin/env python3
"""Independent exact checks. Run without -O from this directory."""
import csv
from functools import cache
from itertools import combinations, product
from math import gcd, comb
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise SystemExit('Run without -O. Assertions are part of this verifier.')


@cache
def coefficients(e, r, s):
    # Homogeneous pieces of adj(I + y T^r + z T^s).
    # The integral inverse identity is checked directly on every use.
    adj = {(0,0):1}
    out = [(0,0,0,1)]
    for total in range(1,e):
        for i in range(total+1):
            j = total-i
            x = adj.get((i-1,j),0) + adj.get((i,j-1),0)
            pos = (r*i+s*j) % e
            y = 0 if pos else e*x//total
            assert pos or e*x % total == 0
            adj[i,j] = y-x
            if y != x:
                out.append((i,j,pos,y-x))
    return out


def inverse(e, r, s):
    w = [0]*e
    for i,j,k,x in coefficients(e,r%e,s%e):
        w[k] += x << ((r*i+s*j)//e)
    # Check (1+T^r+T^s) w(T) as an exact integer identity.
    value = w[:]
    for i,x in enumerate(w):
        value[(i+r)%e] += x << ((i+r)//e)
        value[(i+s)%e] += x << ((i+s)//e)
    assert not any(value[1:]) and value[0] % 2 == 1
    g = gcd(*w)
    assert value[0] % g == 0
    if value[0] < 0:
        g = -g
    D = value[0]//g
    w = [x//g for x in w]
    assert gcd(*w,D) == 1
    # Test whether T w(T) = lambda w(T) modulo a divisor of D.
    # Build a Bezout linear functional L with L(w)=1 mod D.
    common, shifted = D, 0
    for i,x in enumerate(w):
        y = w[i-1] * (1 if i else 2)
        h = gcd(common,x)
        if h == common:
            continue
        b = pow(x//h, -1, common//h)
        a = (h-b*x)//common
        assert a*common+b*x == h
        common, shifted = h, (a*shifted+b*y) % D
        if common == 1:
            break
    assert common == 1
    Q = gcd(D, *(shifted*x-w[i-1]*(1 if i else 2) for i,x in enumerate(w)))
    if Q > 1:
        assert pow(shifted,e,Q) == 2 % Q
    return D, w, Q, shifted


def exposed(e, values):
    # Incorporate the possible multiplicities of one gap at each step.
    best = [0] + [max(values)+1]*(e-1)
    for d in sorted(set(values)):
        if best[d % e] <= d:
            continue
        if values.count(d) == 1:
            yield d
        old = best[:]
        for j in range(1,e//gcd(e,d)):
            for i,value in enumerate(old):
                target = (i+j*d) % e
                if best[target] > value+j*d:
                    best[target] = value+j*d


def multiplicative(e,a,b,c,data):
    D,w,Q,lam = data
    if a == 1:
        u = D
        while not u%3:
            u //= 3
        if u > 1:
            return 'C'
    if D == 1:
        return 'X'

    def row(j):
        h = D
        cost = 0
        for i,x in enumerate(w):
            value = (x << ((i+j)//e)) - w[(i+j)%e]
            k = gcd(D,value)
            if k != D:
                h = gcd(h,k)
                cost += k
        return D//h, cost

    for d in exposed(e,(a,b,c)):
        if Q > 1 and pow(lam,a,Q) != 1 and pow(lam,d,Q) != 1:
            return 'B'
        h,x = row(a)
        if h == 1:
            break
        k,y = (h,0) if d == a else row(d)
        if k > 1 and 2*(x+y) < D:
            return 'G'
        if (2*e+1)*e*k + 4*e*h < h*k:
            return 'U'
    return 'X'


def normalized(e,L):
    # Inclusion-exclusion over the distinct prime divisors of e.
    primes = [p for p in range(2,e+1) if e % p == 0
              and all(p%j for j in range(2,p))]
    return sum((-1)**len(S)*comb(L//prod(S),3)
               for k in range(len(primes)+1) for S in combinations(primes,k))


def prod(values):
    n = 1
    for v in values:
        n *= v
    return n


def check_grid():
    unresolved = set()
    total = 0
    with Path('grid.csv').open() as fp:
        table = list(csv.DictReader(fp))
    assert [int(row['e']) for row in table] == list(range(2,8))
    for row in table:
        e = int(row['e'])
        L = int(row['limit'])
        assert (1 << L) <= (1 << (43*e))*e**(18*e) < (1 << (L+1))
        size = normalized(e,L)
        total += size
        hist = dict.fromkeys('ABCGUX',0)
        hist['A'] = size
        missing = []
        div = [set(d for d in range(1,u+1) if not u%d)
               for u in range(L+1)]
        # Reindex by gaps r=b-a, s=c-a. If a does not divide e
        # and e does not divide r then r forces a|r. If e|r,
        # the first gap away from eZ forces a|s or a|r unless
        # b=s. The case a>e and e|a is already excluded.
        for r,s in combinations(range(1,L),2):
            options = div[e] | div[r]
            if r % e == 0:
                options.update(div[s], [s-r])
            data = inverse(e,r,s)
            if L-s < 1:
                continue
            g = gcd(e,r,s)
            for a in options:
                if a+s > L or (g > 1 and gcd(g,a)>1):
                    continue
                b,c = a+r,a+s
                if e % a and any(j%a for j in exposed(e,(r,s,b,c))):
                    continue
                method = multiplicative(e,a,b,c,data)
                hist['A'] -= 1
                hist[method] += 1
                if method == 'X':
                    missing.append((a,b,c))
                    unresolved.add((e,a,b,c))
        assert hist == {k:int(row[k]) for k in hist}, (e,hist)
        assert sorted(missing) == [tuple(map(int,k.split('/')))
                                   for k in row['residual'].split()]
        print(f'e={e}  {size:,} normalized triples  {len(missing)} residual',flush=True)
    print(f'{total:,} total normalized triples')
    return unresolved


def pmod(x,y):
    assert y
    while x.bit_length() >= y.bit_length():
        x ^= y << (x.bit_length()-y.bit_length())
    return x


def pgcd(a,b):
    while a:
        a,b = pmod(b,a),a
    return b


def quotient(x,y):
    # Exact division, starting at the constant coefficient.
    k = (y & -y).bit_length()-1
    assert y and not x % (1<<k)
    x >>= k
    y >>= k
    n = x.bit_length()-y.bit_length()
    z = 0
    for i in range(n+1):
        if x & 1:
            x ^= y
            z |= 1<<i
        x >>= 1
    assert not x
    return z


def pmul(a,b):
    v = 0
    for c in bin(a)[2:]:
        v <<= 1
        if c == '1':
            v ^= b
    return v


def psquare(x,modulus):
    # Frobenius inserts zero coefficients at all odd degrees.
    q = 0
    while x:
        i = x.bit_length()-1
        q |= 1 << (2*i)
        x ^= 1 << i
    return pmod(q,modulus)


def is_irred(poly):
    n = poly.bit_length()-1
    if n < 2 or poly%2 == 0:
        return False
    x = 2
    for k in range(1,n+1):
        x = psquare(x,poly)
        if n%k == 0 and k<n and pgcd(poly,x^2) != 1:
            return False
    return x == 2


def degrees_check(poly,degrees):
    # On a squarefree polynomial, count roots in subfields for every
    # divisor of a listed degree. Inclusion by divisibility determines
    # the counts for each degree, and the degree sum leaves none over.
    assert poly.bit_length()-1 == sum(degrees)
    n = max(degrees)
    x = 2
    for k in range(1,n+1):
        x = psquare(x,poly)
        if any(j%k == 0 for j in degrees):
            count = pgcd(poly,x^2).bit_length()-1
            assert count == sum(j for j in degrees if k%j == 0)


def shift(v):
    return v[1:] + [2*v[0]]


def entry(v,j):
    e = len(v)
    return v[j%e] << (j//e)


def R(case,v):
    e,a,b,c = case
    assert len(v) == e
    return [sum(entry(v,i+j) for j in [0,a,b,c]) for i in range(e)]


def read_case(row):
    case = tuple(int(row[k]) for k in ('e','a','b','c'))
    return case,int(row['m']),list(map(int,row['w'].split()))


def rational(case,m,w):
    assert m > 1 and m%2 and R(case,w) == [m]+[0]*(len(w)-1)
    powers = [entry(w,j) for j in (0,*case[1:])]
    assert all(powers)
    low = sum(min(j,0) for j in powers)
    A0 = (1 << -low) ^ (1 << (m-low))
    B0 = 0
    for use in product([0,1],repeat=4):
        k = sum(i*j for i,j in zip(use,powers))
        B0 ^= 1 << (k-low)
    return A0,B0


def eigen(w,p):
    assert gcd(w[0],p) == 1 and all(q%p for q in w)
    lam = w[1]*pow(w[0],-1,p) % p
    assert gcd(lam,p)==1
    assert all((x*lam-y)%p == 0 for x,y in zip(w,shift(w)))


def mono(case,y):
    e,a,b,c = case
    assert len(y) == e and set(y) <= {0,1}
    return {i for i in range(e)
            if y[i] == y[(i+a)%e] == y[(i+b)%e] == y[(i+c)%e]}


def route(case,y,changes):
    v = y.copy()
    assert not mono(case,y)
    for j in map(int,changes):
        v[j] ^= 1
        assert not mono(case,v)
    assert v == y[1:]+y[:1]


def check_binary(unresolved):
    flip = meet = 0
    with Path('binary.csv').open() as fp:
        for row in csv.DictReader(fp):
            case,m,w = read_case(row)
            unresolved.remove(case)
            p = int(row['p'])
            assert p > 1 and m%p == 0
            eigen(w,p)
            A,B = rational(case,m,w)
            y = list(map(int,row['bits']))
            assert not mono(case,y)
            z = y.copy()
            z[int(row['bit'])] ^= 1
            assert mono(case,z) == {0}
            if row['kind'] == 'flip':
                route(case,y,row['steps'])
                assert not row['degree']
                flip += 1
            else:
                assert row['kind'] == 'meet'
                z[int(row['steps'])] ^= 1
                assert z == y[1:]+y[:1]
                assert not mono(case,z)
                G = A^B
                assert G
                G >>= (G & -G).bit_length()-1
                for k in [m-w[0],*w]:
                    assert k
                    bad = (1<<abs(k)) | 1
                    while (u := pgcd(G,bad)) > 1:
                        G = quotient(G,u)
                assert G.bit_length()-1 == int(row['degree']) > 0
                meet += 1
    assert (flip,meet) == (13,15)
    print(f'Binary lists: {flip} paths and {meet} monochrome junctions')


def check_curves(unresolved):
    groups = {}
    with Path('curves.csv').open() as fp:
        rows = list(csv.DictReader(fp))
    for row in rows:
        case,m,w = read_case(row)
        A0,B0 = rational(case,m,w)
        assert all(gcd(m,x)==1 for x in w)
        assert pgcd(A0,B0) == 3
        A,B = quotient(A0,3),quotient(B0,3)
        L = B.bit_length()-3
        assert A.bit_length() <= B.bit_length() and L>0
        if case == (3,1,3,5):
            assert (m,w) == (5,[1,-2,2])
        else:
            assert m>3
            eigen(w,m)
        P,Q = int(row['P']),int(row['Q'])
        d = P.bit_length()-1
        assert d == Q.bit_length()-1 and is_irred(P) and is_irred(Q)
        assert pgcd(P,B) == 1
        pa,pb = [1],[1]
        for _ in range(d):
            pa.append(pmul(pa[-1],A))
            pb.append(pmul(pb[-1],B))
        Z = 0
        for i in range(d+1):
            if Q>>i & 1:
                Z ^= pmul(pa[i],pb[d-i])
        assert Z.bit_length()-1 == d*(L+2)
        derivative = sum((Z>>i & 1) << (i-1) for i in range(1,Z.bit_length(),2))
        assert pgcd(Z,derivative)==1
        reverse = sum((P>>i & 1) << (d-i) for i in range(d+1))
        assert P != reverse
        S = quotient(quotient(Z,P),reverse)
        parts = list(map(int,row['degrees'].split()))
        assert min(parts)>0 and sum(parts)==L
        degrees_check(S,[d*j for j in parts])
        sums = {0}
        for j in parts:
            sums |= {z+j for z in sums}
        previous = groups.get(case,(m,w,L,set(range(L+1)),L))
        assert previous[:3] == (m,w,L)
        groups[case] = (m,w,L,previous[3]&sums,gcd(previous[4],*(d*j for j in parts)))
    assert len(groups)==6 and len(rows)==21
    for case,(m,w,L,sizes,g) in groups.items():
        assert sizes == {0,L} and g == 1
        unresolved.remove(case)
    print(f'One-variable curves: {len(rows)} specializations for {len(groups)} supports')


def mod_list(v,p):
    return [x%p for x in v]


def add(v,c,w,p):
    return mod_list([x+c*y for x,y in zip(v,w)],p)


def mixed_path(case,m,w,labels,changes):
    A,B = rational(case,m,w)
    assert w[0] and A%2 == 0 and B%2
    assert R(case,w) == [m]+[0]*(len(w)-1)
    C = mod_list(w,m)
    Cp = mod_list(shift(C),m)
    lines = [{tuple(add([0]*len(w),i,base,m)) for i in range(m)}
             for base in [C,Cp]]
    assert all(mod_list(R(case,x),m) == [0]*len(w) and 0 not in x
               for x in labels)
    assert labels[-1] == mod_list(shift(labels[0]),m)
    for x,y,(axis,step,central) in zip(labels[:-1],labels[1:],changes,strict=True):
        assert y == add(x,step,[C,Cp][axis],m)
        assert (tuple(x) in lines[axis]) == (tuple(y) in lines[axis]) == central
    assert len(changes)+1 == len(labels)
    assert not mono(case,[int(v<0) for v in w])
    assert {j%len(w) for j in (0,*case[1:])} == set(range(len(w)))
    # Work with exponents of a primitive mth root. Setting v0=0 after
    # a parameter rescaling normalizes the nonzero cosets.
    nonzero = {tuple(add(u,0,C,m)) for u in
               [add(list(x),j,Cp,m) for x in lines[0] for j in range(m)]
               if u[0]==0 and any(u)}
    target = [0,1,2] if m==5 else [0,1,0,3]
    assert nonzero == {tuple(mod_list([c*j for j in target],m)) for c in range(1,m)}
    poles = []
    for k in range(m):
        order = -1
        for j in [0,*case[1:]]:
            t = entry(w,j)
            if (entry(target,j)+k*t)%m == 0:
                order += abs(t) & -abs(t)
        poles.append(order)
    if m == 5:
        assert poles[3] == 1 and quotient(B,3) == (1<<8)+1
    else:
        assert [k for k,t in enumerate(poles) if t>=0] == [0,3]
        assert B.bit_length()-1 == 21 and quotient(B,3).bit_length()-1 == 20


def check_special(unresolved):
    mixed_path((3,1,3,5),5,[1,-2,2],
               [[1,1,3],[3,4,1],[1,3,2]],[(1,4,False),(0,3,True)])
    case = (4,1,6,7)
    mixed_path(case,7,[-3,2,-2,6],
               [[1,1,3,3],[5,3,1,2],[6,2,4,6],[1,3,3,2]],
               [(0,1,False),(1,4,False),(0,4,False)])
    unresolved.remove(case)
    case = (6,1,3,8)
    w = [3,-4,6,0,-2,-2]
    v = [1,2,9,1,9,5]
    assert R(case,w)==[11]+[0]*5 and mod_list(R(case,v),11)==[0]*6
    y = [1,1,1,0,0,0]
    route(case,y,'132153')
    y[3] ^= 1
    assert mono(case,y) == {0}
    z = add(v,1,w,11)
    assert 0 not in z and add(z,7,shift(shift(w)),11) == mod_list(shift(v),11)
    unresolved.remove(case)
    case = (6,1,2,3)
    w = [-1,2,-2,4,-4,2]
    u = [1,-1,2,-2,4,-4]
    assert R(case,w)==[3]+[0]*5 and R(case,u)==[0,3]+[0]*4
    assert mod_list(shift(w),3) == mod_list([-x for x in u],3)
    assert 0 not in mod_list(w,3)
    route(case,[0,1,1,1,0,0],'201231')
    for i in range(2,6):
        assert {1,2,3}&{(i+j)%6 for j in range(4)}
        assert 5 in {(i+j)%6 for j in range(4)}
    unresolved.remove(case)
    # The binary surface includes these residual cases, and length two
    # invokes the positive binomial results separately.
    surfaces = [t for t in unresolved if t[0] >= 3]
    assert len(surfaces)==6
    for e,a,b,c in surfaces:
        assert e%a==0 and c-b==b-a and gcd(a,b)==1 and a>=3
        reached = {(1,)+(0,)*(a-1)}
        todo = list(reached)
        for word in todo:
            for i in range(a):
                if word[(i+1)%a] == word[(i+2)%a]:
                    continue
                changed = word[:i]+(1-word[i],)+word[i+1:]
                if changed not in reached:
                    reached.add(changed)
                    todo.append(changed)
        assert len(reached)==(1<<a)-2
        unresolved.remove((e,a,b,c))
    expected = {(1,3,4):(5,3,86800,33), (2,3,4):(7,2,551200,39),
                (2,4,5):(7,4,1412320,41), (3,5,6):(9,6,4753840,45)}
    for (a,b,c),(u,v,betti,N) in expected.items():
        unresolved.remove((2,a,b,c))
        assert u == sum(1<<(j//2) for j in (0,a,b,c) if j%2==0)
        assert v == sum(1<<(j//2) for j in (0,a,b,c) if j%2)
        degrees = (u+v-1,u+2*v-1,5 if v%2 else 13)
        H = sum((x-1)*(y-1) for i,x in enumerate(degrees) for y in degrees[i:])
        assert betti == prod(degrees)*(1+H)
        assert ((betti-1)**2).bit_length()==N<=28+6*c
    assert not unresolved
    print('The remaining cases match the explicit paths, binary surface and length two.')


def arithmetic():
    checked = 0
    for e in range(2,1025):
        assert 24*e*(2*e*e+5*e) < 24*e*(5*e*e) < 128*e**3
    with Path('grid.csv').open() as fp:
        table = list(csv.DictReader(fp))
    for row in table:
        e = int(row['e'])
        for c in range(3,int(row['limit'])+1):
            # Raw complete intersection series, then positive shifted series.
            raw,positive = [],[]
            for j in range(e+1):
                raw.append(sum(comb(2*c+i-1,i)*2**i*
                               comb(2*e+j-i-1,j-i)*3**(j-i) for i in range(j+1)))
                positive.append(sum(comb(2*c+i-1,i)*
                                    comb(2*e+j-i-1,j-i)*2**(j-i)
                                    for i in range(j+1)))
            P = 4**c * 9**e
            total = 0
            for j in range(e+1):
                coef = sum((-1)**i*comb(2*c+2*e+j,i)*raw[j-i] for i in range(j+1))
                total += P*coef - (j>0)*(-1)**j
            assert total == P*sum(positive[e::-2])+e%2
            assert total-1 <= Fraction(243,2)**e*Fraction(144,25)**c < 2**(7*e+3*c)
            checked += 1
    print(f'Exact coefficient and threshold comparisons: {checked:,}')


if __name__ == '__main__':
    arithmetic()
    pending = check_grid()
    check_binary(pending)
    check_curves(pending)
    check_special(pending)
