#!/usr/bin/env python3
"""Find small real changes of basis for the toric path bound.

This optional NumPy search uses smooth matrix scaling. verify.py checks the
resulting integer witnesses by different, entirely integral computations.
"""
import csv
import math
import numpy as np

ORDERS = (0, 1, 2)
PRECISION = 1 << 15
RADIUS = 1 << 12


def incidence(key, e):
    p, x, y, z, sign = key
    pos = sorted((e*sign*t+p//2) % p-p//2 for t in (0, x, y, z))
    return tuple(i-pos[0] for i in pos)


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


def start_tensor(e, slots):
    diff = [(slots[0]-u) % e for u in slots[1:]]
    weight = np.exp2(np.array(slots)/e)
    cost = weight.sum()
    prob = weight/cost
    factors = (prob[0]*.5**((np.arange(e)+slots[0])//e))
    fac = math.factorial
    tensor = np.zeros((e, 3, 3, 3, 3, 3, 3))
    for idx in np.ndindex(tensor.shape[1:]):
        n, r, h, g, u, v = idx
        for drop in range(3):
            k = 2-h-n-r-drop
            m = k+g+u+v
            if k >= 0 and 0 < m <= 3:
                term = (fac(m)/(fac(k)*fac(g)*fac(u)*fac(v))
                        *prob[0]**k*prob[1]**g*prob[2]**u*prob[3]**v)
                tensor[(slice(None),)+idx] += (1+drop)*term*factors**drop
    grid = np.indices(tensor.shape[1:])
    degree = sum(grid[3:])-sum(grid[:3])
    center = ((np.arange(e)-(e-1)/2)/e).reshape((-1, 1, 1, 1, 1, 1, 1))
    tensor *= np.exp2(center*degree[None, ...])
    return tensor, diff, cost


def act(A, M, j):
    tmp = np.moveaxis(A, j+1, 1)
    img = M @ tmp.reshape((len(A), tmp.shape[1], -1))
    return np.moveaxis(img.reshape(tmp.shape), 1, j+1)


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


def matrix_power(B, t, tiny=1e-12):
    w, V = np.linalg.eigh(B)
    return (V*np.maximum(w, tiny)[:, None, :]**t) @ V.swapaxes(1, 2)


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


def certify(key, e, channel, buckets=1, offset=0):
    p = key[0]
    uu = incidence(key, e)
    first, second = uu[3], uu[3-channel]
    slots = [first, second]+[u for u in reversed(uu) if u not in (first,second)]
    A, diffs, Z = start_tensor(e, slots)
    if not all(diffs):
        return (-1e10, None)
    plan = paths(e, diffs, offset)
    G = optimize(A, diffs, plan, buckets)
    k = math.floor(math.log2(Z))
    alpha = 2**(k-(e-1)/(2*e))/Z
    out = [*key, e, channel, buckets, offset, k]
    indexes = np.arange(e)
    for j in range(3):
        degree = np.array(ORDERS if j == 0 else (0, 1, 2))[None, None, :]
        H = np.rint(PRECISION*G[j]*alpha**degree).astype(np.int64)
        out += H.ravel().tolist()
        sel = np.array([g[-1] for g in plan]) if j == 0 else indexes
        column = (sel+slots[j+1]) % e
        a = RADIUS*np.exp2(column/e)
        factor = (np.floor(a)/a)[:, None, None]/alpha
        M = np.repeat(np.eye(degree.shape[-1])[None, :, :], e, axis=0)
        M[sel] = H[sel*buckets//e]*factor**degree/PRECISION
        A = act(A, M, 3+j)
        A = act(A, np.roll(np.linalg.inv(M).swapaxes(1, 2), -diffs[j], axis=0), j)
    margin = p-4*e*math.log2(Z)-terminal_norms(A, plan, False)
    return margin, out



if __name__ == "__main__":
    margin, row = certify((1439, 329, 464, 828, 1), 75, 1)
    if margin < .1:
        raise ArithmeticError("insufficient numerical margin")
    print("Approximate margin in bits", margin)
    with open("bases.csv", "w", newline="", encoding="ascii") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["slot", "scale"]+[f"g{i}{j}" for i in range(3) for j in range(3)])
        for i, slot in enumerate((223, 212, 0)):
            writer.writerow([slot, row[9]]+row[10+9*i:19+9*i])
