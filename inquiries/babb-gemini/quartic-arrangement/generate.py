#!/usr/bin/env python3
"""Find small real changes of basis for the degree-1409 coefficient.

This optional NumPy search uses smooth matrix scaling. verify.py checks the
resulting integer witnesses by different, entirely integral computations.
"""
import csv
import math
from itertools import product
import numpy as np


E = 86
SLOTS = (240, 218, 167, 0)
DIFF = tuple((240-u) % E for u in SLOTS[1:])
DEGREES = tuple(product(range(3), repeat=4))
ZERO = (0,)*4


def paths():
    cuts = [j*43//7 for j in range(8)]
    return [[(r-22*t) % E for t in range(a,b)]
            for r in (0,1) for a,b in zip(cuts, cuts[1:])]


def multiply(A, B):
    C = np.zeros_like(A)
    for idx in DEGREES:
        if A[idx]:
            target = tuple(slice(k,3) for k in idx)
            source = tuple(slice(0,3-k) for k in idx)
            C[target] += A[idx]*B[source]
    return C


def row_power(weights):
    unit = np.zeros((3,)*4)
    unit[ZERO] = 1
    variables = [np.roll(unit, 1, j) for j in range(4)]
    z = variables[3]
    W = sum(w*x for w,x in zip(weights,variables))
    V = (W-z)/weights[2]
    T = multiply(unit-z,unit-V)-unit
    M = multiply(W,unit+3*T+W)-multiply(multiply(T,T),T)
    result = M.copy()
    for j in range(1,8):
        M = -multiply(M,T)
        result += math.comb(j+2,2)*M
    return result


def start():
    table = {}
    coeff = []
    for i in range(E):
        key = tuple(1 << ((i+u)//E) for u in SLOTS)
        if key not in table:
            table[key] = row_power(key)
        coeff.append(table[key])
    coeff = np.array(coeff)
    Z = sum(2.**(u/E) for u in SLOTS)
    tensor = np.zeros((E, 3,3,3, 3,3,3))
    for h,x,y,g,u,v in np.ndindex(tensor.shape[1:]):
        k = 2-h-x-y
        if k >= 0:
            tensor[:,h,x,y,g,u,v] = coeff[:,k,g,u,v]
            if k > 0:
                tensor[:,h,x,y,g,u,v] -= coeff[:,k-1,g,u,v]
    # Balance the scales at each slot. Undo them in the integer witnesses.
    radius = 2**((np.arange(E)-(E-1)/2)/E)/Z
    grid = np.indices(tensor.shape[1:])
    for j in range(3):
        def power(u, d):
            return np.roll(radius,-u).reshape((-1,)+(1,)*6)**d
        tensor *= power(SLOTS[0],2*(j==0)-grid[j])
        tensor *= power(SLOTS[j+1],grid[j+3])
    return tensor, Z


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



if __name__ == "__main__":
    A, Z = start()
    G = optimize(A, DIFF, paths(), 1)
    scale = 2**(4-(E-1)/(2*E))/Z
    with open("bases.csv", "w", newline="", encoding="ascii") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["slot"]+[f"b{i}{j}" for i in range(3) for j in range(3)])
        for slot, basis in zip(SLOTS[1:],G):
            witness = np.rint((1<<14)*basis[0]*scale**np.arange(3))
            writer.writerow([slot]+witness.astype(np.int64).ravel().tolist())
