"""Carry cycles for three additional families."""
from collections import defaultdict
from itertools import product
from math import gcd


def graph(name):
    if name == 1:
        states = list(range(-3, 14))
        edges = [(c, (13*x - 3*y + c)//2, x, y)
                 for c in states for x, y in product(range(2), repeat=2)
                 if not (x - y + c) % 2]
        return states, edges
    delay = name
    carries = range(-1, 3)
    states = list(product(product(range(2), repeat=3),
                          product(carries, repeat=delay)))
    index = {v: i for i, v in enumerate(states)}
    edges = []
    for i, (xs, cs) in enumerate(states):
        for x, c in product(range(2), carries):
            if name == 2:
                y = xs[0] + xs[2] - x + c - 2*cs[0]
            else:
                y = x + xs[1] - xs[0] + cs[0] - 2*c
            if y in (0, 1):
                j = index[(xs[1:] + (x,), cs[1:] + (c,))]
                edges.append((i, j, x, y))
    return list(range(len(states))), edges


def scc(states, edges):
    adj, rev = defaultdict(list), defaultdict(list)
    for i,j,x,y in edges:
        adj[i].append(j)
        rev[j].append(i)
    order, seen = [], set()
    for v in states:
        stack = [(v, False)]
        while stack:
            u, finished = stack.pop()
            if finished:
                order.append(u)
            elif u not in seen:
                seen.add(u)
                stack.append((u, True))
                stack.extend((j, False) for j in adj[u])
    seen = set()
    for v in order[::-1]:
        if v in seen:
            continue
        part, todo = {v: 0}, [v]
        seen.add(v)
        odd = False
        for u in todo:
            for j in rev[u]:
                if j not in seen:
                    part[j] = 1 - part[u]
                    todo.append(j)
                    seen.add(j)
                elif j in part and part[j] == part[u]:
                    odd = True
        if odd:
            yield part


def check(name):
    states, edges = graph(name)
    for part in scc(states, edges):
        inside = [(i,j,x,y) for i,j,x,y in edges if i in part and j in part]
        if len({x for i,j,x,y in inside}) < 2 or len({y for i,j,x,y in inside}) < 2:
            continue
        h = dict.fromkeys(part, 0)
        for _ in part:
            improved = False
            for i,j,x,y in inside:
                t = h[i]+1+2*(x-y)
                if t<h[j]:
                    h[j] = t
                    improved = True
            if not improved: break
        ok = all(1+2*(x-y)+h[i]-h[j]>=0 for i,j,x,y in inside)
        print(name,len(states),len(edges),len(part),len(inside),min(h.values()),ok)


if __name__ == '__main__':
    for a in [1,2,4]: check(a)
