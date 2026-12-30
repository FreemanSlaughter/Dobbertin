#!/usr/bin/env python3
"""Optional NumPy search for the integer matrices of edges.csv.

Write CSV to stdout. Floating-point operations suggest bases only.
The independent checker verify.py uses integer matrix operations throughout.
"""
import csv
import sys
from itertools import product
from math import factorial, prod
import numpy as np


N = 88
SLOTS = (0, 171, 173, 208)
STATES = tuple(product(range(3), repeat=4))


def tensors():
    rows = np.zeros((N, 3, 3, 3, 3))
    cols = np.zeros_like(rows)
    for a in STATES:
        m = sum(a)
        if not m:
            continue
        cols[(slice(None),)+a] = (m == 2)
        count = factorial(m)//prod(factorial(j) for j in a)
        for i in range(N):
            w = [1 << ((i+u)//N) for u in SLOTS]
            scale = prod(t**j for t, j in zip(w, a))
            if m >= 2:
                scale = scale*(m-a[0])//w[1]**(m-2)
                rows[(i,)+a] = count*scale//m
            else:
                rows[(i,)+a] = count*scale
    return rows, cols


def messages(tensor, other, direction):
    # Sum out three indices using the current vectors from neighboring sites.
    vec = [np.roll(v, direction*u, axis=0) for v, u in zip(other, SLOTS)]
    result = []
    for axis in range(4):
        x = np.moveaxis(tensor, axis+1, 1)
        others = [v for i, v in enumerate(vec) if i != axis]
        result.append(np.einsum("eabcd,eb,ec,ed->ea", x, *others, optimize=True))
    return normalize(np.array(result))


def normalize(X):
    return X/X.sum(axis=-1, keepdims=True)


def initialize(rows, cols):
    B = np.tile(np.array([1., .2, .03]), (4, N, 1))
    for _ in range(60):
        A = messages(rows, B, -1)
        new = normalize(.25*B + .75*messages(cols, A, 1))
        error = np.max(abs(new-B))
        B = new
        if error < 1e-12:
            break
    matrices = []
    for i, u in enumerate(SLOTS):
        # A Householder reflection selects the distinguished state 0.
        a, b = A[i], np.roll(B[i], -u, axis=0)
        w = np.sqrt(normalize(a*b))
        w[:, 0] += 1
        H = np.eye(3)[None, :, :] - (
            2*w[:, :, None]*w[:, None, :]/(w*w).sum(axis=1)[:, None, None])
        H[:, 0] *= -1
        matrices.append(H*(b/a)[:, None, :]**.5)
    return matrices


def act(A, M, j):
    x = np.moveaxis(A, j+1, 1)
    y = M @ x.reshape(N, 3, -1)
    return np.moveaxis(y.reshape(x.shape), 1, j+1)


def binary(T):
    out = np.zeros((N, 2, 2, 2, 2))
    for k in STATES:
        bits = tuple(int(t > 0) for t in k)
        out[(slice(None),)+bits] += T[(slice(None),)+k]**2
    return np.sqrt(out)


def apply_pair(rows, cols, matrices):
    A, B = rows.copy(), cols.copy()
    for j, u in enumerate(SLOTS):
        G = matrices[j]
        A = act(A, G, j)
        B = act(B, np.roll(np.linalg.inv(G).transpose(0, 2, 1), u, axis=0), j)
    A /= A[:, 0, 0, 0, 0, None, None, None, None]
    B /= B[:, 0, 0, 0, 0, None, None, None, None]
    return A, B


def transfer_gradient(rows, cols):
    """Differentiate the logarithm of a squared group norm."""
    def both(A):
        return np.einsum("jdabc,jdefg->jaebfcg", A, A).reshape(-1, 4, 4, 4)

    X, Y = both(rows), both(cols)
    matrices = np.einsum("jabc,jdec->jadeb", X, Y).reshape(-1, 16, 16)
    diag = np.array([1., 0., 0., 1.])
    end = diag
    for _ in range(8):
        end = np.kron(end, diag)
    end = end.reshape([4]*9)
    rot = (1, 0, 3, 4, 5, 6, 7, 8, 2)
    forward = []
    state = end
    for M in matrices:
        x = state.swapaxes(1, 2).reshape(16, -1)
        forward.append(x)
        state = (M.T @ x).reshape([4]*9).swapaxes(1, 2).transpose(rot)
    norm = (state*end).sum()
    state = end/norm
    grad = np.empty_like(matrices)
    for i in reversed(range(len(matrices))):
        x = state.transpose(np.argsort(rot)).swapaxes(1, 2).reshape(16, -1)
        grad[i] = forward[i] @ x.T
        state = (matrices[i] @ x).reshape([4]*9).swapaxes(1, 2)
    adj = grad.reshape(-1, 4, 4, 4, 4)

    def single(g, A):
        x = g.reshape(-1, 2, 2, 2, 2, 2, 2).transpose(0, 1, 3, 5, 2, 4, 6)
        x = x.reshape(-1, 8, 8)
        return (A.reshape(-1, 2, 8) @ (x+x.transpose(0, 2, 1))).reshape(A.shape)

    return (single(np.einsum("jadeb,jdec->jabc", adj, Y), rows),
            single(np.einsum("jadeb,jabc->jdec", adj, X), cols))


def gradients(A, B):
    k = np.arange(N)
    perm = (pow(43, -1, N)*k) % N
    left = A[perm].transpose(0, 1, 3, 4, 2)
    right = B[(perm+171) % N].transpose(0, 1, 4, 3, 2)
    F, G = np.empty_like(left), np.empty_like(right)
    for group in np.array_split(k, 3):
        F[group], G[group] = transfer_gradient(left[group], right[group])
    return (F[43*k % N].transpose(0, 1, 4, 2, 3),
            G[43*(k-171) % N].transpose(0, 1, 4, 3, 2))


def coupled(T, norms, gradient):
    scale = gradient/norms
    for axis in range(1, 5):
        scale = np.take(scale, [0, 1, 1], axis=axis)
    result = []
    for axis in range(1, 5):
        x = np.moveaxis(T, axis, 1)[:, 1:].reshape(N, 2, -1)
        y = np.moveaxis(T*scale, axis, 1)[:, 1:].reshape(N, 2, -1)
        result.append(x @ y.transpose(0, 2, 1))
    return result


def power(M, t, tol=1e-12):
    eigenvalues, V = np.linalg.eigh(M)
    coeff = np.maximum(eigenvalues, tol)**t
    return (V*coeff[:, None, :]) @ V.transpose(0, 2, 1)


def search():
    rows, cols = tensors()
    G = initialize(rows, cols)
    for g, weight in zip(G, (1.55, 1.61, 1.61, 1.61)):
        g[:, 1:] *= weight
    for iteration in range(22):
        T, V = apply_pair(rows, cols, G)
        A, B = binary(T), binary(V)
        F, H = gradients(A, B)
        left = coupled(T, A, F)
        right = coupled(V, B, H)
        for j, u in enumerate(SLOTS):
            X = left[j]
            Y = np.roll(right[j], -u, axis=0)
            if iteration < 12:
                # Balance total weight on the two active states.
                w = np.trace(Y, axis1=1, axis2=2)/np.trace(X, axis1=1, axis2=2)
                G[j][:, 1:] *= w[:, None, None]**.17
            else:
                # Balance their two-by-two Gram matrices.
                Z = power(X, .5)
                D = np.linalg.inv(Z)
                middle = power(Z @ Y @ Z, .5, 1e-16)
                G[j][:, 1:] = power(D @ middle @ D, .16) @ G[j][:, 1:]
    return np.rint(np.array(G)*4096).astype(int)


def main():
    M = search()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["i", "slot"]+[f"g{r}{c}" for r, c in product(range(3), repeat=2)])
    for i in range(N):
        for j, u in enumerate(SLOTS):
            out.writerow([i, u, *M[j, i].ravel()])


if __name__ == "__main__":
    main()
