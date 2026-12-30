"""Class counts and expected APN lifts in binary dimension 37.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd, isqrt
from pathlib import Path
import sys

N = 37
H = 616318177
R = 223
M = (1 << N) - 1
K = (H - 1)//(2*N)
BASE = pow(5, N, H)


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p) + 1))


def rotate(d):
    return min((d << i) % M for i in range(N))


def orbit(d):
    return min(rotate(d), rotate(pow(d, -1, M)))


def families():
    k = N // 2
    gold = {1 + (1 << i) for i in range(1, N) if gcd(i, N) == 1}
    kasami = {1 + (1 << (2*i)) - (1 << i) for i in range(1, N) if gcd(i, N) == 1}
    welch = {(1 << k) + 3}
    niho = {(1 << k) + (1 << ((-pow(4, -1, N)) % N)) - 1}
    inverse = {M - 1}
    assert N % 5 and niho == {(1 << 18) + (1 << 9) - 1}
    assert {orbit(d) for d in gold} & {orbit(d) for d in kasami} == {3}
    return gold | kasami | welch | niho | inverse


def main():
    assert H*R == M and prime(H) and prime(R)
    assert prime(N) and all(pow(2, N, p) == 1 for p in (R, H))
    assert 2*K == 32*3*167*1039 and gcd(2*K, N) == 1
    assert BASE == 316079027 and pow(BASE, 2*K, H) == 1 and pow(BASE, K, H) == H-1
    for p in (2, 3, 167, 1039):
        assert prime(p) and pow(BASE, 2*K//p, H) != 1

    # Only k=0,K are fixed by inversion after quotienting by rotation.
    # There the only fixed s are 1 and R-1.
    units = (R-1)*(H-1)
    rows = K + 1
    lifts = rows*(R-1)
    classes = (units//N+4)//2
    assert (rows,lifts,classes) == (8328625,1848954750,1848954530)
    assert lifts-classes == R-3
    print("unit exponents", units)
    print("rows", rows, "lifts", lifts, "classes", classes)
    print("subgroup input labels", K)

    powers = {(a << j) % M for d in families() for a in (d,pow(d,-1,M)) for j in range(N)}
    rotations = {rotate(d) for d in powers}
    representatives = {orbit(d) for d in rotations}
    # Generate the row index independently of any collision data.
    sought = {d % H for d in powers if pow(d, 2*K, H) == 1}
    row = {}
    e = 1
    for k in range(rows):
        if e in sought:
            row[e] = k
        e = (e*BASE) % H
    normalized = {d for d in powers if d % H in row}
    assert {orbit(d) for d in normalized} == representatives
    assert (len(powers),len(rotations),len(representatives),len(normalized)) == (2775,75,38,38)
    assert {d for d in normalized if row[d % H] in (0,K)} == {M-1}
    print("standard residues",len(powers),"rotations",len(rotations),"classes",len(representatives))
    print("standard lifts",len(normalized))
    for d in sorted(normalized,key=lambda x: (row[x % H],x % R)):
        print(d,row[d % H],d % R,orbit(d))
    if len(sys.argv) == 2:
        actual = [int(line) for line in Path(sys.argv[1]).read_text().splitlines()]
        assert len(actual) == len(normalized) and set(actual) == normalized
        print("matched all standard lifts")
    else:
        assert len(sys.argv) == 1


if __name__ == '__main__':
    main()
