"""Finite checks of four-distance reduction and characteristic-two path sums.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from fractions import Fraction
from itertools import product
from collections import Counter

if not __debug__:
    raise SystemExit("Run this program with assertions enabled.")


def check_steps():
    stats = Counter()
    for choices in product(range(4), repeat=4):
        # Each step is absent or has length i, i+5, or i+10.
        lengths = sorted(i+5*(q-1) for i,q in enumerate(choices,1) if q)
        if not lengths:
            continue
        s = lengths[0]
        graph = {i: length for length in lengths for i in range(1,5)
                 if (i*s-length)%5==0}
        best = [0]+[10**6]*4
        paths = [set() for _ in range(5)]
        def visit(i, seen, path, length):
            if length>best[i]:
                return
            if length<best[i]:
                best[i]=length
                paths[i].clear()
            paths[i].add(path)
            for c,w in graph.items():
                v=(c+i)%5
                if v not in seen:
                    visit(v,seen|{v},path+(c,),length+w)
        visit(0,{0},(),0)
        _,a,b,c,d=best
        assert a==s and b<=2*s and c<=s+b and d<=min(s+c,2*b)
        assert paths[1]=={(1,)}
        if b<2*s:
            assert paths[2]=={(2,)}
            if c<s+b:
                assert paths[3]<={(3,),(4,4)}
                if (4,4) in paths[3]:
                    assert 2*d==c<3*s
                stats[1]+=1
            else:
                assert paths[4]<={(4,),(2,2)}
                stats[2]+=1
        elif d<s+c:
            assert paths[4]=={(4,)}
            stats[3]+=1
        elif c<3*s:
            assert paths[2]<={(2,),(1,1)}
            assert paths[3]=={(3,)}
            assert {(1,3),(3,1)}<=paths[4]<={(4,),(1,3),(3,1)}
            stats[4]+=1
        else:
            assert best==[s*i for i in range(5)]
            stats[5]+=1
    assert sum(stats.values())==4**4-1
    print("Step patterns, in proof order and then integral",*[stats[i] for i in range(1,6)])


def project(k,a,b,j,m,scale):
    # Project the edge numerator character S^a(1+(1+...+S^(b-a-1))K).
    # All coordinates have a common scale which also multiplies the 1.
    v=[0]*5
    v[a]=scale
    for i in range(a,b):
        for r,c in enumerate(k):
            v[(i+r)%5]+=c*(m if i+r>=5 else 1)
    return tuple(v[i] for i in range(1,5) if i!=j)


def cross(k,j,steps,m,scale):
    # Return the Laurent polynomial numerator of the cross coefficient
    # over the common denominator given by all internal positions.
    ans=set()
    def add_path(a,visited,edges):
        if a<j:
            for d in steps:
                if a+d<=j:
                    p=project(k,a,a+d,j,m,scale)
                    add_path(a+d,visited|{a},edges+[p])
            return
        terms={(0,0,0)}
        for i in range(1,j):
            if i not in visited:
                edges.append(tuple(scale*int(v==i) for v in range(1,5) if v!=j))
        for x,y,z in edges:
            terms.symmetric_difference_update({(u+x,v+y,w+z) for u,v,w in terms})
        ans.symmetric_difference_update(terms)
    add_path(0,set(),[])
    return ans


def check_tie():
    tests = hits = 0
    for k0,k1,k2,k3,b in product(range(-3,4),repeat=5):
        k=(2*k0,2*k1,2*k2,2*k3,b)
        if not any(project(k,0,3,3,2,2)):
            continue
        if not b and k0 in (-1,0):
            continue
        tests+=1
        if not cross(k,3,[1,3],2,2):
            if b:
                assert (k0,k1,k2,k3,b)==(-1,1,0,0,1)
            else:
                assert k3==0 and (k1==0 or k2==0)
            hits+=1
    print("Tie at three, tests and zero sums",tests,hits)


def check_chain():
    units = sorted({Fraction(i,j) for i in range(-7,8,2) for j in range(1,8,2)})
    for h in [1,2]:
        hits = 0
        steps = [1,3,4] if h==1 else [1,4]
        for a,b in product(units,repeat=2):
            scale = a.denominator*b.denominator*2
            k=[-scale,0,0,0, int(b*scale/2)]
            k[h]=int(a*scale)
            assert not cross(k,h+1,steps,2,scale)
            value=cross(k,4,steps,2,scale)
            assert (not value)==(a==1 and (h==1 or b==1))
            hits+=int(not value)
        print("Chain to",h+1,"tests and simultaneous zeros",len(units)**2,hits)


if __name__=="__main__":
    check_steps()
    check_tie()
    check_chain()
