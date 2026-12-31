#!/usr/bin/env python3
"""Independent arithmetic and polynomial checks for split Kasami lifts."""
from csv import DictReader
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable Python assertions by running without -O.")


def cutoffs():
    with Path("cutoffs.csv").open() as source:
        table = list(DictReader(source))
    assert [int(r['index']) for r in table]==list(range(3,257))
    assert 3*12**4<2**16
    for r in table:
        p,m = int(r['index']), int(r['base_degree'])
        for slots in [(1,2,2,8),(1,4,4,4)]:
            D = sum(slots)-min(slots)
            assert 2**m <= 3*(D**p)**4 < 2**(m+1)
        assert m<=15*p
    print(f'{len(table)} base-degree cutoffs')


def initial_rows():
    # Expand F(x)+F(x+U) in four distinct formal slots over F2.
    terms = set()
    for one,u in product(range(2),repeat=2):
        options = ["x"]+one*["1"]+u*["u"]
        for word in product(options,repeat=4):
            terms.symmetric_difference_update((word,))
    for degrees,height in [((1,2,2,8),10),((1,4,4,4),8)]:
        active = set()
        for word in terms:
            slot_order = sum(d for d,c in zip(degrees,word) if c=='x')
            assert slot_order<=height
            if slot_order!=height:
                continue
            R = tuple(d*((j>0)-(c=='x')) for j,(d,c) in enumerate(zip(degrees,word)))
            U = tuple(d*(c=='u') for d,c in zip(degrees,word))
            active.add((R,U))
        expected = set()
        for j in range(1,4):
            if degrees[j]!=degrees[1]:
                continue
            for k in (0,j):
                R = tuple(d*(i==j) for i,d in enumerate(degrees))
                U = tuple(d*(i==k) for i,d in enumerate(degrees))
                expected.add((R,U))
        assert active==expected
    print("Both collision equations expanded over the four formal slots")


def mul(a,b,limit=1000000):
    # Monomials are sorted tuples of variable indices.
    out = set()
    for s,t in product(a,b):
        if len(s)+len(t)<=limit:
            out.symmetric_difference_update((tuple(sorted(s+t)),))
    return out


def k2():
    tests = 0
    for p in range(3,17):
        # Set s=t+t²=1 for the tangent calculation since every mixed
        # contribution has the common scalar s^(p-2).
        forms = []
        for shift in range(p):
            f = {()}
            for i in range(p):
                h = (i+shift)%p
                f = mul(f,{(),(i,),(h,h)},3)
            forms.append(f)
        for a,b in combinations(range(p),2):
            if gcd(p,b-a)!=1:
                continue
            cone = {tuple(sorted((i,j,j))) for i in range(p)
                    for j in ((i+a)%p,(i+b)%p)}
            assert forms[a]^forms[b]==cone
            for i in range(p):
                derivative = set()
                for word in cone:
                    if word.count(i)%2:
                        pos=word.index(i)
                        derivative.symmetric_difference_update((word[:pos]+word[pos+1:],))
                assert derivative=={(j,j) for j in ((i+a)%p,(i+b)%p)}
            assert {(j*(a-b))%p for j in range(p)}==set(range(p))
            tests += 1
    # Direct multiplication in t,u,v at p=3.
    def value(shift):
        U = [{(0,)},{(0,),(1,)},{(0,),(2,)}]
        out = {()}
        for i in range(3):
            z = U[(i+shift)%3]
            out = mul(out,U[i]^mul(z,z))
        return out
    s = {(0,),(0,0)}
    cubic = {(1,1,1),(2,2,2),(1,2,2)}
    D = {(1,1,1,2),(1,1,2,2,2)}
    assert value(0)^value(1)==mul(s,cubic)^D
    assert value(1)^value(2)==mul({(1,1,2),(1,2,2)},s^{(1,),(2,),(1,2)})
    assert all((t**3+t+1)%2 for t in (0,1))
    print(f'{tests} tangent cones and both index-three factorizations')


def rank(rows):
    pivots = {}
    for w in rows:
        while w:
            k = w.bit_length()
            if k not in pivots:
                pivots[k]=w
                break
            w ^= pivots[k]
    return len(pivots)


def mask(indices):
    return sum(1<<j for j in indices)


def nullity(p,S):
    # Euclidean algorithm over F2[T].
    a,b = mask([0,p]),mask(S)
    while b:
        while a and a.bit_length()>=b.bit_length():
            a ^= b<<(a.bit_length()-b.bit_length())
        a,b = b,a
    return a.bit_length()-1


def k3():
    # Normalize the three offsets by subtracting one and dividing by the
    # difference of two of them. This permutes the row and column indices
    # independently. The final exponent test uses only interval endpoints.
    trinomials = singular = steps = 0
    nullities = set()
    for p in range(5,152):
        if any(p%d==0 for d in range(2,p)):
            continue
        for t in range(2,p):
            S = (0,1,t)
            rows = [mask((i+a)%p for a in S) for i in range(p)]
            r = nullity(p,S)
            assert rank(rows)==p-r
            assert r*(r-1)<=p-1 and r<=(p+2)//3 and 2*r<p
            trinomials += 1
            if not r:
                continue
            singular += 1
            nullities.add(r)
            for h in range(1,p):
                gap = lambda s:min((s-a)*pow(h,-1,p)%p for a in S if a!=s)
                s = max(S,key=gap)
                assert gap(s)>=r
                H = [(h*i)%p for i in range(r)]
                C = mask((i+s)%p for i in H)
                assert rank(rows[i]&C for i in H)==r
                assert rank(rows[i]&~C for i in range(p) if i not in H)==p-r
                alpha = [(i not in H)+4*((C>>i)&1) for i in range(p)]
                assert sum(alpha)==p+3*r and 1 in alpha
                assert sum(alpha[i]!=alpha[(i+h)%p] for i in range(p))<=4<p
                steps += 1
    print(f'{trinomials:,} trinomials through index 151, {singular} singular, '
          f'{steps:,} cyclic minor tests, nullities {sorted(nullities)}')


def polynomials():
    # Expand determinants directly by permutation terms, compare with the
    # complementary minors formula and rule out all shifted products.
    tests = 0
    for p in (5,7):
        for S in combinations(range(p),3):
            rows = [mask((i+a)%p for a in S) for i in range(p)]
            poly = set()
            for perm in permutations(range(p)):
                if all(rows[i]&(1<<j) for i,j in enumerate(perm)):
                    out = {()}
                    for i,j in enumerate(perm):
                        out = mul(out,{(i,),(j,j,j,j)})
                    poly ^= out
            expected = set()
            for d in range(p+1):
                for I,J in product(combinations(range(p),d),repeat=2):
                    maskJ = mask(J)
                    if rank(rows[i]&maskJ for i in I)<d:
                        continue
                    if rank(rows[i]&~maskJ for i in range(p) if i not in I)<p-d:
                        continue
                    cols = tuple(j for j in range(p) if j not in J)
                    expected.add(tuple(sorted(I+4*cols)))
            assert poly==expected
            for i,j in combinations(range(p),2):
                assert any(term.count(i)==term.count(j) for term in poly)
            for h in range(p):
                out = {()}
                for i in range(p):
                    out = mul(out,{(i,),((i+h)%p,)*4})
                assert out!=poly
            tests += 1
    assert [[j for j in range(d+1) if (2*j-d)%3==0]
            for d in range(2,6)]==[[1],[0,3],[2],[1,4]]
    print(f'{tests} full determinants at indices five and seven, all degree cases')


if __name__=="__main__":
    cutoffs()
    initial_rows()
    k2()
    k3()
    polynomials()
