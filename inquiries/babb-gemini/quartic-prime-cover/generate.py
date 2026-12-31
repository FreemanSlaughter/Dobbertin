#!/usr/bin/env python3
"""Optional NumPy basis search after generate.cpp.

Run in the directory containing need.csv and moments.csv. No output of this
program is trusted by verify.py. The search adapts the local power series
in quartic-marked and the path scaling in quartic-toric-bound.
"""
import csv
import gzip
import io
import math
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import numpy as np

KNOWN = {(1367,15,408,526,-1), (1291,13,264,420,1)}
REPEATED = {(1303,13,267,371,1), (1303,151,164,681,1)}
DEGREES = tuple(product(range(3), repeat=4))
ZERO = (0,)*4


def candidates(key):
    p, x, y, z, sign = key
    choices = []
    for e in range(2, 201):
        r = sorted((sign*e*t+p//2) % p - p//2 for t in (0,x,y,z))
        slots = tuple(t-r[0] for t in reversed(r))
        if 4*slots[0] >= p or math.gcd(e, *slots) != 1:
            continue
        if key in REPEATED:
            if e != 25:
                continue
        elif len({u % e for u in slots}) < 4:
            continue
        Z = sum(2.**(u/e) for u in slots)
        margin = p/e - 4*math.log2(Z)
        if margin > -1.8:
            choices.append((margin, e, slots, Z))
    return sorted(choices, reverse=True)

def multiply(A, B):
    C = np.zeros_like(A)
    for idx in DEGREES:
        if A[idx]:
            target = tuple(slice(k,3) for k in idx)
            source = tuple(slice(0,3-k) for k in idx)
            C[target] += A[idx]*B[source]
    return C


@lru_cache(None)
def row_power(weights):
    unit = np.zeros((3,)*4)
    unit[ZERO] = 1
    variables = [np.roll(unit, 1, j) for j in range(4)]
    z = variables[3]
    W = sum(w*x for w,x in zip(weights,variables))
    V = (W-z)/weights[2]
    T = multiply(unit-z,unit-V)-unit
    M = multiply(W,unit+T-2*V+W)-multiply(multiply(V,V),T)
    for den in (-T, V, V):
        result = M.copy()
        for _ in range(7):
            result = M + multiply(result,den)
        M = result
    return M


def act(A, M, j):
    tmp = np.moveaxis(A, j+1, 1)
    img = M @ tmp.reshape((len(A), tmp.shape[1], -1))
    return np.moveaxis(img.reshape(tmp.shape), 1, j+1)


def matrix_power(B, t, tiny=1e-12):
    w, V = np.linalg.eigh(B)
    return (V*np.maximum(w, tiny)[:, None, :]**t) @ V.swapaxes(1, 2)



def paths(e, differences, offset):
    d = differences[0]
    g = math.gcd(e, d)
    n = e//g
    size = n//2
    for h in differences[1:]:
        if h % g == 0:
            t = h//g * pow(d//g, -1, n) % n
            size = min(size, t, n-t)
    count = max(2, math.ceil(n/size))
    groups = []
    for i in range(g):
        for b in range(count):
            groups.append([(i+(offset-j)*d) % e for j in
                           range(b*n//count, (b+1)*n//count)])
    return groups


def terminal_norms(A, plan, gradients=True):
    e = len(A)
    block = A.reshape(e, 3, 9, 3, 9).transpose((0, 2, 4, 1, 3))
    fwd = block.reshape((e, 81, 3, 3))
    rev = fwd.swapaxes(2, 3)
    left = np.empty((e, 3, 3))
    right = np.empty_like(left)
    value = 0
    for group in plan:
        state = np.eye(3)
        for i in group:
            left[i] = state
            state = (rev[i] @ state @ fwd[i]).sum(axis=0)
        norm = np.trace(state)
        value += math.log2(norm)
        if gradients:
            state = np.eye(3)/norm
            for i in reversed(group):
                right[i] = state
                state = (fwd[i] @ state @ rev[i]).sum(axis=0)
    if not gradients:
        return value
    B = act(act(A, left, 0), right, 3)
    covariances = []
    for j in range(6):
        x = np.moveaxis(A, j+1, 1).reshape((e, A.shape[j+1], -1))
        y = np.moveaxis(B, j+1, 1).reshape((e, A.shape[j+1], -1))
        gram = x @ y.swapaxes(1, 2)
        covariances.append((gram + gram.swapaxes(1, 2))*.5)
    return covariances


def optimize(raw, differences, plan, buckets):
    e = len(raw)
    end = np.array([g[-1] for g in plan])
    sites = [end, np.arange(e), np.arange(e)]
    groups = [np.arange(e)*buckets//e for _ in range(3)]
    bases = [np.repeat(np.eye(d)[None, :, :], buckets, axis=0)
             for d in (3, 3, 3)]
    A = raw
    for _ in range(28):
        cov = terminal_norms(A, plan)
        for j in range(3):
            sel = sites[j]
            classes = groups[j][sel]
            X = np.zeros_like(bases[j])
            Y = np.zeros_like(X)
            np.add.at(X, classes, cov[3+j][sel])
            np.add.at(Y, classes, cov[j][(sel-differences[j]) % e])
            sm = np.eye(X.shape[-1])[None, :, :]*1e-8
            Z = matrix_power(X+sm, .5)
            V = np.linalg.inv(Z)
            bal = matrix_power(Z @ (Y+sm) @ Z, .5, 1e-16)
            update = matrix_power(V @ bal @ V, .18)
            bases[j] = update @ bases[j]
            M = np.repeat(np.eye(X.shape[-1])[None, :, :], e, axis=0)
            M[sel] = update[classes]
            A = act(A, M, 3+j)
            inverse = np.linalg.inv(M).swapaxes(1, 2)
            A = act(A, np.roll(inverse, -differences[j], axis=0), j)
    return bases



def start(e, slots):
    weights = [tuple(1 << ((i+u)//e) for u in slots) for i in range(e)]
    types = Counter(weights)
    idx = {w:i for i,w in enumerate(types)}
    coeff = np.stack([row_power(w) for w in types])
    # When the extreme slots coincide, collect the powers of the same
    # variable and leave only the state zero in the last edge dimension.
    if slots[0] % e == 0:
        merged = np.zeros_like(coeff)
        for k in range(3):
            for j in range(k+1):
                merged[:,k,:,:,0] += coeff[:,k-j,:,:,j]
        coeff = merged
    tensor = np.zeros((len(types), 3,3,3, 3,3,3))
    for h,x,y,g,u,v in np.ndindex(tensor.shape[1:]):
        if slots[0] % e == 0 and (y or v):
            continue
        k = 2-h-x-y
        if k >= 0:
            tensor[:,h,x,y,g,u,v] = coeff[:,k,g,u,v]
            if k:
                tensor[:,h,x,y,g,u,v] -= coeff[:,k-1,g,u,v]
    return tensor, np.array(list(types.values())), [idx[w] for w in weights]


def scale_single(A, multiplicity, nslot):
    # Same matrix on every occurrence of one edge type.
    n = len(A)
    G = [np.eye(3)[None, :, :] for _ in range(nslot)]
    for _ in range(12):
        for j in range(nslot):
            flat = A.reshape(n,-1)
            w = multiplicity/(flat*flat).sum(axis=-1)
            def weighted_gram(axis):
                B = np.moveaxis(A,axis,1).reshape(n,3,-1)
                return np.einsum("ijk,ilk,i->jl", B,B,w)[None,:,:]
            X,Y = weighted_gram(j+4), weighted_gram(j+1)
            sm = np.eye(3)[None, :, :]*1e-8
            Z = matrix_power(X+sm, .5)
            V = np.linalg.inv(Z)
            bal = matrix_power(Z @ (Y+sm) @ Z, .5, 1e-16)
            M = matrix_power(V @ bal @ V, .25)
            G[j] = M @ G[j]
            A = act(A,M,j+3)
            A = act(A,np.linalg.inv(M).swapaxes(1,2),j)
    flat = A.reshape(n,-1)
    value = multiplicity @ np.log2((flat*flat).sum(axis=-1))
    return value, G


def point(key, e, slots):
    tensor, mult, _ = start(e, slots)
    value, matrices = scale_single(tensor, mult, 2 if slots[0] % e == 0 else 3)
    w = 18 + max(0, slots[0]//e - 4)*2
    row = [*key,e,0,0]
    for G in matrices:
        row.extend(round(float(x)*(1 << w)) for x in G.ravel())
    return key[0]-value, row


def chain(key, e, slots, Z, classes):
    tensor, _, order = start(e, slots)
    A = tensor[order]
    radius = 2**((np.arange(e)-(e-1)/2)/e)/Z
    grid = np.indices(A.shape[1:])
    for j in range(3):
        def power(u, d):
            return np.roll(radius,-u).reshape((-1,)+(1,)*6)**d
        A *= power(slots[0],2*(j==0)-grid[j])
        A *= power(slots[j+1],grid[j+3])
    diff = [(slots[0]-u) % e for u in slots[1:]]
    plan = paths(e,diff,0)
    G = optimize(A,diff,plan,classes)
    scale = math.floor(math.log2(Z))
    alpha = 2**(scale-(e-1)/(2*e))/Z
    row = [*key,e,classes,scale]
    for j in range(3):
        H = G[j]*alpha**np.arange(3)
        row.extend(round(float(x)*(1 << 18)) for x in H.ravel())
        ids = np.array([g[-1] for g in plan]) if not j else np.arange(e)
        M = np.repeat(np.eye(3)[None,:,:], e, axis=0)
        M[ids] = G[j][ids*classes//e]
        A = act(A, M, 3+j)
        inv = np.linalg.inv(M).swapaxes(1,2)
        A = act(A, np.roll(inv,-diff[j],axis=0), j)
    return key[0]-terminal_norms(A,plan,False)-4*e*math.log2(Z), row


def choose(key):
    choices = candidates(key)
    attempts = []
    for a,e,slots,Z in choices:
        if a < -1.5:
            break
        x = point(key,e,slots)
        attempts.append(x)
        if x[0] >= 1:
            return x
    for a,e,slots,Z in choices:
        if slots[0] % e == 0:
            continue
        for count in (1,4,12,e):
            x = chain(key,e,slots,Z,count)
            attempts.append(x)
            if x[0] >= .1:
                return x
            if x[0] < -4 and count >= 4:
                break
    return max(attempts,default=(-1e10,None))


def store(file, data):
    with open(file, "wb") as f, gzip.GzipFile(
            filename="", fileobj=f, mode="wb", mtime=0) as z:
        z.write(data)


def run():
    store("moments.csv.gz", Path("moments.csv").read_bytes())
    buf = io.StringIO()
    dst = csv.writer(buf, lineterminator="\n")
    dst.writerow(["p","a","b","c","sign","e","classes","scale","matrices"])
    totals = Counter()
    failures = []
    with open("need.csv", newline="", encoding="ascii") as fh:
        src = csv.reader(fh)
        next(src)
        for fields in src:
            key = tuple(map(int, fields))
            if key in KNOWN:
                totals["prior"] += 1
                continue
            value, row = choose(key)
            if value < .1:
                print("Check",key,value,flush=True)
                failures.append(key)
                continue
            totals["paths" if row[6] else "single"] += 1
            dst.writerow(row[:8]+[" ".join(map(str,row[8:]))])
    store("bases.csv.gz", buf.getvalue().encode("ascii"))
    print(dict(totals))
    if failures:
        raise ArithmeticError(f"Check {len(failures)} cases.")


if __name__ == "__main__":
    run()
