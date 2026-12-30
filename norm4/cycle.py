"""Trace monomials on the trace-one set in dimensions 6 through 39.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu

All comparisons of trace products use exact sets of orbit representatives.
No field generator or sampled trace values are used.
"""


def check(a):
    N = (1 << a) - 1
    S = [1 << i for i in range(a)]

    def key(x):
        # A trace is zero for an even repetition count. Otherwise its
        # reduced polynomial has the entire rotation orbit as support.
        rotations = [((x << i) & N) + (x >> (a-i)) for i in range(a)]
        rep = min(rotations)
        return rep if rotations.count(rep) % 2 else None

    # Every allowed nonzero exponent is a sum of two differences.
    # Rotate one positive term to 1 and enumerate the other three.
    candidates = set()
    for x in S:
        for y in S:
            for z in S:
                e = (1 - x + y - z) % N
                if e:
                    candidates.add(key(e))
    candidates.discard(None)
    seen = {}
    for e in candidates:
        # T_1 T_e = sum_{j in S} T_{e+j}. Distinct orbits are disjoint.
        product = set()
        for j in S:
            b = key((e+j) % N)
            if b is not None:
                product.symmetric_difference_update({b})
        if not product:
            raise AssertionError(('zero product', a, e))
        signature = frozenset(product)
        if signature in seen:
            raise AssertionError(('equal products', a, seen[signature], e))
        seen[signature] = e
    print(a, len(candidates), len(seen), flush=True)


if __name__ == '__main__':
    print('a nonzero_trace_orbits distinct_products')
    for a in range(6, 40):
        check(a)
