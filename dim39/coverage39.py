"""Independent coverage and positive-answer checks in dimension 39.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from pathlib import Path
import sys

M = 2**39 - 1
P, R = 8191 * 121369, 7 * 79
K, beta = 12743640, 886479183


def apn_residues(m, low):
    """Compute the small-field list by powers of T in the chosen basis."""
    h = (1 << m) - 1
    elts = []
    x = 1
    for _ in range(h):
        elts.append(x)
        x <<= 1
        if x > h:
            x ^= (1 << m) | low
    assert x == 1 and len(set(elts)) == h
    logs = {v: j for j, v in enumerate(elts)}
    def apn(d):
        pairs = {1}
        for t in range(2, h, 2):
            y = elts[d * logs[t] % h] ^ elts[d * logs[t + 1] % h]
            if y in pairs:
                return False
            pairs.add(y)
        return True
    good = {d for d in range(1, h) if apn(d)}
    assert good == {d*2 % h for d in good} == {pow(d,-1,h) for d in good}
    return good


def standard():
    special = {M-1, (1<<19)+3, (1<<19)+(1<<29)-1}
    for i in range(1,39):
        if gcd(i,39)==1:
            special.add(1+(1<<i))
            special.add(1+(1<<(2*i))-(1<<i))
    return {(v<<j)%M for t in special for v in (t,pow(t,-1,M)) for j in range(39)}


def rotate(d):
    return min((d<<j)%M for j in range(39))


def orbit(d):
    return min(rotate(d),rotate(pow(d,-1,M)))


def main():
    assert M == P*R and K*78 == 8190*121368
    assert all(all(p % i for i in range(2,p) if i*i <= p) for p in (7,79,8191,121369))
    powers = standard()
    by_p = {}
    for d in powers:
        by_p.setdefault(d % P, set()).add(d)
    a,b = apn_residues(3,3),apn_residues(13,27)
    assert a=={3,5,6} and len(b)==351
    assert all(d%7 in a and d%8191 in b and gcd(d,M)==1 for d in powers)
    # Each sign/rotation coset of the first direct factor occurs exactly once.
    roots = {pow(2,j,P)*s%P for j in range(39) for s in (1,-1)}
    assert len(roots)==78
    x=1
    normalized=set()
    for i in range(K//2+1):
        if i:
            assert x not in roots
        normalized.update(by_p.get(x,()))
        normalized.update(by_p.get(P-x,()))
        if i<K//2:
            x=x*beta%P
    assert x*x%P==1 and x%8191==1
    # Inversion-fixed rotation classes are in bijection with admissible roots of 1.
    raw = len(a)*78*len(b)*121368
    fixed_p = 2
    fixed_m = 4
    rows = (len(b)*121368//39+fixed_p)//2
    cells = rows*len(a)*78
    classes = (raw//39+fixed_m)//2
    print("eligible residues",raw,"rows",rows,"lifts",cells,"classes",classes)
    assert rows == 546157 and cells == 127800738
    rotations = {rotate(d) for d in powers}
    base = {orbit(d) for d in powers}
    assert {orbit(d) for d in normalized} == base
    print("standard residues",len(powers),"rotations",len(rotations),
          "classes",len(base),"normalized",len(normalized))
    for d in sorted(normalized):
        print(d,d%P,d%R,orbit(d))
    if len(sys.argv)>1:
        found=list(map(int,Path(sys.argv[1]).read_text().splitlines()))
        assert sorted(found)==sorted(normalized)
        print("The survivor list equals the normalized standard powers.")


if __name__=='__main__':
    main()
