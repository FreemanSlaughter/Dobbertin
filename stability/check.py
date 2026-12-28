"""Reproduce the signed-triple theorem and run regression tests."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from stability import Template, classify, ROOT
from verify import covers, degree_bound, field, prime_base, witness


def triples():
    fields = {}
    for line in (ROOT/"secants"/"moduli.txt").read_text().splitlines():
        n,t = map(int,line.split())
        fields[n] = field(n,t)
    primes = {n:prime_base(n) for n in fields}
    data = set()
    for line in Path(__file__).with_name("triples.csv").read_text().splitlines():
        n,d,x,y = map(int,line.split(","))
        witness(n,d,x,y,fields[n])
        assert (n,d) not in data
        data.add((n,d))
    print("Field witnesses",len(data))
    total = Counter()
    for ell in range(3,9):
        counts = Counter()
        ident = [[int(i==j) for j in range(ell)] for i in range(ell)]
        q = (1,)+(0,)*(ell-1)
        for i,j in combinations(range(1,ell),2):
            for a,b,c in product((-1,1),repeat=3):
                p = tuple(a if t == 0 else b if t == i else c if t == j else 0
                          for t in range(ell))
                if Template(ell,p,q).matches:
                    expected = "standard"
                else:
                    K = degree_bound(p,q,ident)
                    covers(ell,p,q,K,primes,data)
                    expected = "stable"
                counts[expected] += 1
                for v,w in ((p,q),(q,p),(tuple(-x for x in p),tuple(-x for x in q))):
                    assert classify(ell,v,w,0)["status"] == expected
        total.update(counts)
        print("ell",ell,dict(counts))
    assert total == {"standard":14, "stable":434}
    print("Total", dict(total))


def regression():
    def evidence(ell,p,q):
        res = classify(ell,p,q,0)
        assert res["status"] == "stable", res
        return res["evidence"]
    for ell,p,q in [(4,[1,1,-1],[1]),(2,[1,3],[1]),(2,[-1,1],[1]),
                    (3,[1],[1,0,1]),(1,[-1],[1])]:
        assert classify(ell,p,q,0)["status"] == "standard"
    assert classify(2,[1,0,1],[3],0)["status"] == "outside domain"
    assert evidence(1,[11],[3])["source"] == "report-III"
    assert evidence(5,[1,0,1],[1,1])["source"] == "gold-duality"
    # (11 + T)(1 + T^2) in the cubic field, then invert the ratio.
    e = evidence(3,[1,0,1],[13,1,11])
    assert e["reciprocal"] and e["binomial"] == dict(a=11,b=1,k=1,ell=3)
    assert evidence(6,[1,0,20],[1])["binomial"] == dict(a=1,b=5,k=7,ell=3)
    assert evidence(7,[1,0,-7],[1])["source"] == "signed"
    assert evidence(3,[-7,1],[1])["source"] == "signed"
    assert evidence(3,[39,27],[1])["source"] == "blocks"
    assert evidence(2,[5,3],[1])["source"] == "poles"
    assert evidence(2,[15,9<<15],[1])["source"] == "poles"
    assert evidence(2,[9,8],[7,-8])["source"] == "secants"
    assert classify(3,[3,2,-1],[1],0)["status"] == "open"
    assert classify(3,[3,2,-1],[1],23)["evidence"]["passes"]
    print("Regression tests passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    triples()
    regression()
