"""Independent mixed-volume check for two sites using integer convex hulls."""
from fractions import Fraction
from itertools import combinations, product
from math import comb

from check import bounds, progression

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def determinant(m):
    if not m:
        return 1
    if len(m) == 1:
        return m[0][0]
    return sum((-1)**i*x*determinant([r[:i]+r[i+1:] for r in m[1:]])
               for i, x in enumerate(m[0]) if x)


def volume(points):
    """Return d! times volume by coning a triangulated hull to the origin."""
    d = len(points[0])
    assert (0,)*d in points
    # The polytopes are downward closed. Pick an initial simplex on the axes.
    simplex = [(0,)*d]
    for i in range(d):
        axis = [p for p in points if p[i] and sum(p) == p[i]]
        if not axis:
            return 0
        simplex.append(max(axis))
    center = tuple(map(sum, zip(*simplex)))  # (d+1) times an interior point

    def plane(face):
        # Homogeneous determinant for a test point preceding the facet.
        mat = [p + (1,) for p in face]
        coefs = [(-1)**j*determinant([r[:j]+r[j+1:] for r in mat]) for j in range(d+1)]
        sign = sum(x*y for x, y in zip(coefs, center+(d+1,)))
        assert sign != 0
        return coefs if sign < 0 else [-x for x in coefs]

    facets = {f: plane(f) for f in combinations(sorted(simplex), d)}
    for point in points:
        visible = [f for f, c in facets.items()
                   if c[-1]+sum(x*y for x, y in zip(c, point)) > 0]
        horizon = set()
        for face in visible:
            del facets[face]
            horizon.symmetric_difference_update(combinations(face, d-1))
        for ridge in horizon:
            face = tuple(sorted(ridge+(point,)))
            facets[face] = plane(face)
    # The absolute constant term equals the simplex determinant.
    return sum(abs(c[-1]) for c in facets.values())


def interpolate(values):
    """Monomial coefficients from consecutive values at 0,1,...,d."""
    out = [Fraction(0)]*len(values)
    basis = [Fraction(1)]
    k = 0
    while values:
        for i, x in enumerate(basis):
            out[i] += values[0]*x
        values = [b-a for a, b in zip(values, values[1:])]
        basis = [(a-k*b)/(k+1) for a, b in zip([0]+basis, basis+[0])]
        k += 1
    return out


def euler(supports, vertical=False):
    # Variables 0,1 are x and 2,3 are y. For each pair either keep a
    # subset, or merge and keep or delete the resulting coordinate.
    answer = 0
    actions = [((), 1), (('x',), -1), (('y',), -1), (('x', 'y'), 1),
               (('m',), 1), ((), -1)]
    if vertical:
        # Fixing x cancels the y-only and empty contributions.
        actions = [(('x', 'y'), 1), (('x',), -1)]
    for choices in product(actions, repeat=2):
        sign = choices[0][1]*choices[1][1]
        d = sum(len(s) for s, _ in choices)
        if d < 2:
            continue

        def project(p):
            return tuple({'x': p[i], 'y': p[i+2], 'm': p[i]+p[i+2]}[variable]
                         for i, (keep, _) in enumerate(choices) for variable in keep)

        left, right = ({project(p) for p in support} for support in supports)
        # Homogeneity recovers the bivariate volume from V(z,1).
        values = [volume(sorted({tuple(z*x+y for x, y in zip(a, b))
                                 for a in left for b in right})) for z in range(d+1)]
        coeff = interpolate(values)
        answer += sign * sum(coeff[i]/comb(d, i) for i in range(1, d))
    assert answer.denominator == 1
    return int(answer)


def boxes(A):
    for a, b in zip(*A):
        pts = list(product((0, a), (0, b)))
        yield [p+(0, 0) for p in pts] + [(0, 0)+p for p in pts]


def main():
    for A in ([[1, 2], [3, 1]], [[0, 3], [2, 0]], [[1, 0], [3, 4]],
              [[4, 3], [2, 5]], progression(2, 3), progression(2, 7)):
        value = euler(tuple(boxes(A)))
        assert value == bounds(A) == bounds(A, reverse=True)
        print(A, value)


if __name__ == "__main__":
    main()
