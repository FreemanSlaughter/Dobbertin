"""Exhaustive check of the eight-vertex tournament lemma, no dependencies."""
from itertools import combinations, product


def enumerate_orders(offset, epsilon):
    # Vertex 2*i is i and vertex 2*i+1 is ell+i for i=0,1,2,3.
    # offset = m - 2*ell. Only offsets -2 through 3 allow reverse triples.
    # Offset 4 represents every remaining case.
    cyclic = set()
    def add(a, b, c):
        cyclic.add(tuple(sorted((a,b,c))))
    if epsilon:
        for i in range(4):
            add(i, i+2, i+4)
    for i in range(3):
        add(2*i, 2*i+1, 2*i+3)
    for i in range(4):
        j = i - offset
        if 0 <= j < 3:
            add(2*i+1, 2*j, 2*j+2)
    states = [{}]
    for v in range(1, 8):
        new = []
        for edges in states:
            for b in product((0,1), repeat=v):
                if all((edges[i,j] == b[j] != b[i]) == ((i,j,v) in cyclic)
                       for i,j in combinations(range(v),2)):
                    new.append({**edges, **{(i,v): b[i] for i in range(v)}})
        states = new
    return states


if __name__ == "__main__":
    # Only offsets -2,...,3 can give a reverse cross triple.
    # Offset 4 represents all the other offsets.
    for epsilon in (0,1):
        for offset in range(-2,5):
            states = enumerate_orders(offset, epsilon)
            print(epsilon, offset, len(states))
            assert len(states) == (2 if offset == 1 else 0)
            for edges in states:
                assert len({edges[i,i+2] for i in range(6)}) == 1
