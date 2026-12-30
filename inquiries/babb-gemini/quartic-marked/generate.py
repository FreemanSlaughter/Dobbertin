#!/usr/bin/env python3
"""Find small real changes of basis for the two cycle certificates.

This optional NumPy search uses smooth matrix scaling. verify.py checks the
resulting integer witnesses by different, entirely integral computations.
"""
import csv
import math
from itertools import product
import numpy as np


DEGREES = tuple(product(range(3), repeat=4))
ZERO = (0,)*4
PAIRED = range(0,16,2)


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
    M = multiply(W,unit+T-2*V+W)-multiply(multiply(V,V),T)
    for den in (-T, V, V):
        result = M.copy()
        for _ in range(7):
            result = M + multiply(result,den)
        M = result
    return M


def start(E,SLOTS):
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
    return tensor, radius


def act(A, M, j):
    tmp = np.moveaxis(A, j+1, 1)
    img = M @ tmp.reshape((len(A), tmp.shape[1], -1))
    return np.moveaxis(img.reshape(tmp.shape), 1, j+1)


def matrix_power(B, t, tiny=1e-12):
    w, V = np.linalg.eigh(B)
    return (V*np.maximum(w, tiny)[:, None, :]**t) @ V.swapaxes(1, 2)



def circuits(A, plan, skip):
    """Form each norm and omit one or two consecutive vertices."""
    e = len(A)
    W = A.reshape(e,3,9,3,9).transpose(0,1,3,2,4).reshape(e,3,3,81)
    H = np.einsum("ehgu,eiju->ehigj",W,W,optimize=True).reshape(e,9,9)
    env = np.empty_like(H)
    for group in plan:
        # Prefixes before the omitted interval. Suffixes after it.
        left = [np.eye(9)]
        for i in group:
            left.append(left[-1] @ H[i])
        right = [np.eye(9)]
        for i in reversed(group):
            right.append(H[i] @ right[-1])
        norm = np.trace(left[-1])
        for r,i in enumerate(group):
            if r+skip <= len(group):
                env[i] = (right[len(group)-r-skip] @ left[r])/norm
            else:
                other = np.eye(9)
                for j in group[1:-1]:
                    other = other @ H[j]
                env[i] = other/norm
    return W, env


def covariances(A, plan):
    e = len(A)
    W, env = circuits(A,plan,1)
    adj = env.reshape(e,3,3,3,3)
    B = np.einsum("egjhi,eiju->ehgu",adj,W,optimize=True)
    B = B.reshape(e,3,3,9,9).transpose(0,1,3,2,4).reshape(A.shape)
    def leg(T,j):
        return np.moveaxis(T,j,1).reshape(e,3,-1)
    out = {}
    for j in (2,3,5,6):
        X = leg(A,j) @ leg(B,j).swapaxes(1,2)
        out[j] = (X+X.swapaxes(1,2))/2
    return out


def balance(X, Y, damp=.18, reg=1e-8):
    sm = np.eye(X.shape[-1])[None,:,:]*reg
    Z = matrix_power(X+sm,.5)
    V = np.linalg.inv(Z)
    B = matrix_power(Z @ (Y+sm) @ Z,.5,reg*reg)
    return matrix_power(V @ B @ V,damp)


def bases(A, diff, plan):
    e = len(A)
    G = {j:np.repeat(np.eye(3)[None,:,:],e,axis=0) for j in (2,3)}
    for _ in range(55):
        cov = covariances(A,plan)
        for j in (2,3):
            X = cov[3+j]
            Y = np.roll(cov[j],diff[j],axis=0)
            M = balance(X,Y)
            G[j] = M @ G[j]
            A = act(A,M,3+j-1)
            inv = np.linalg.inv(M).swapaxes(1,2)
            A = act(A,np.roll(inv,-diff[j],axis=0),j-1)
    return G,A


def pair_basis(A, plan, diff):
    e = len(A)
    W, env = circuits(A,plan,2)
    def gram(j):
        Z = W.reshape(e,3,3,3,3,3,3)
        X = np.moveaxis(Z,3+j,3).reshape(e,3,3,3,27)
        D = np.einsum("ehgmu,eijnu->emnhigj",X,X,optimize=True)
        D = D.reshape(e,3,3,9,9)
        D2 = np.roll(D,diff[1],axis=0)
        C = np.einsum("eabit,ecdtu,eui->eacbd",D,D2,env,optimize=True)
        C = C.reshape(e,9,9)
        return (C+C.swapaxes(1,2))/2
    X = gram(2)[PAIRED].mean(axis=0)
    Y = np.roll(gram(0),diff[2],axis=0)[PAIRED].mean(axis=0)
    return balance(X[None,:,:],Y[None,:,:],.5,1e-12)[0]


def main():
    with open("edges.csv","w",newline="",encoding="ascii") as fh:
        writer = csv.writer(fh,lineterminator="\n")
        writer.writerow(["p","row","slot"]+[f"b{i}{j}" for i in range(3) for j in range(3)])
        for p,e,U in [(1367,104,(193,169,138,0)),(1291,108,(175,113,110,0))]:
            diff = tuple((U[0]-x)%e for x in U)
            g = math.gcd(e,diff[1])
            plan = [[(r-t*diff[1])%e for t in range(e//g)] for r in range(g)]
            A, radius = start(e,U)
            G,A = bases(A,diff,plan)
            for j in (2,3):
                r = np.roll(radius,-U[j])[:,None,None]
                output = np.rint((1<<23)*G[j]*r**np.arange(3)).astype(np.int64)
                for i,H in enumerate(output):
                    writer.writerow([p,i,U[j]]+H.ravel().tolist())
            if p == 1291:
                P = pair_basis(A,plan,diff)
                entries = np.rint((1<<20)*P).astype(np.int64)
                np.savetxt("pair.csv",entries,fmt="%d",delimiter=",")


if __name__ == "__main__":
    main()
