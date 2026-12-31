"""Independent finite-field verification of progression witnesses."""

import csv
import gzip
from hashlib import sha256
from collections import Counter
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required. Run without -O.")

HERE=Path(__file__).resolve().parent


def remainder(x,f):
    while x.bit_length()>=f.bit_length():
        x^=f<<(x.bit_length()-f.bit_length())
    return x


def multiply(x,y,f):
    value=0
    while x:
        if x&1:
            value^=y
        x>>=1
        y<<=1
    return remainder(value,f)


def power(x,d,f):
    p=1
    for t in bin(d)[2:]:
        p=multiply(p,p,f)
        if t=='1':
            p=multiply(p,x,f)
    return p


def modulus(n,tail):
    assert 0<tail<1<<n
    f=(1<<n)|tail
    x=2
    for i in range(1,n+1):
        x=multiply(x,x,f)
        if i<n and n%i==0:
            a,b=f,x^2
            while b:
                a,b=b,remainder(a,b)
            assert a==1
    assert x==2
    return f


def verify(rows):
    seen=set()
    fields={}
    for row in rows:
        n,t,tail=map(int,row[:3])
        x,y=map(lambda v:int(v,16), row[3:])
        if n not in fields:
            fields[n]=modulus(n,tail)
        f=fields[n]
        assert f==((1<<n)|tail) and 0<2*t<n
        assert 0<=x<1<<n and 0<=y<1<<n and (x^y)>1
        positions={(j*t)%n for j in range(4)}
        assert len(positions)==4
        d=sum(1<<j for j in positions)
        assert power(x,d,f)^power(x^1,d,f)==power(y,d,f)^power(y^1,d,f),(n,t)
        assert (n,t) not in seen
        seen.add((n,t))
    return seen


if __name__=="__main__":
    with (HERE/"witnesses.csv").open() as src:
        reader=csv.reader(src)
        assert next(reader)==["n","t","tail","x","y"]
        seen=verify(reader)
    assert Counter(n for n, t in seen) == {67:17,71:17,73:16,79:4,83:1,89:1,97:1}
    assert {(79,22),(89,27),(97,13)} <= seen
    print("Verified",len(seen),"collisions.")
    data = (HERE/"companion.csv").read_bytes()
    assert sha256(data).hexdigest() == "17a9385c9d7dfd64a77f7c31755b127625963c90543f5d841bd0d075db1547e1"
    pairs = [tuple(map(int,r)) for r in list(csv.reader(data.decode("ascii").splitlines()))[1:]]
    assert len(pairs)==len(set(pairs))==17 and seen.intersection(pairs)=={(97,13)}
    # Check applicability of the proposed toric rule only. Its proof and
    # independent mixed-cell calculation belong to the review submission.
    toric = {(n,t) for n,t in pairs if n>=89 and n%7 and ((7*t-5)%n==0 or (7*t+5)%n==0)}
    assert toric=={(89,12)}
    with (HERE/"comparison.csv").open() as src:
        reader=csv.reader(src)
        assert next(reader)==["n","t","status"]
        assert list(reader)==[[str(n),str(t),"witness" if (n,t) in seen else
                               "toric" if (n,t) in toric else "pending"] for n,t in pairs]
    assert len(set(pairs)-seen-toric)==15
    print("Companion table: 1 witness, 1 conditional toric case, 15 pending.")
    # Only check the structural integrity of the optional search plans.
    for ell, s, pack, size in [(7,4,5,3284),(10,3,5,5556),(11,3,5,10499),
                               (13,2,4,10692),(15,1,4,11315)]:
        with gzip.open(HERE/f"plan-{ell}-{s}.txt.gz", "rt") as f:
            rows = [tuple(map(int, line.split())) for line in f]
        assert len(rows)==size
        for k,(a,b,u) in enumerate(rows):
            assert 0<=a<k+ell and 0<=b<k+ell and a!=b
            assert 0<u<1<<(ell*pack)
    print("Five replay plans parsed. No search completeness claim.")
