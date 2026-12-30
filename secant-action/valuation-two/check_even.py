"""Arithmetic and cycle-cover checks for the two parity chains."""
from itertools import permutations


def exceptional_supports():
    for mask in range(1, 32):
        odd = {2*i+1 for i in range(5) if (mask >> i) & 1}
        opposite = next((i for i in odd if i <= 5 and 10-i in odd), 0)
        if opposite:
            cycle = (0, opposite)
        elif 1 in odd:
            cycle = (0, 1, 2)
        elif 3 in odd:
            cycle = (0, 3, 6)
        elif odd == {7, 9}:
            cycle = (0, 4, 1)
        elif odd == {7}:
            cycle = (0, 7, 4, 2)
        else:
            assert odd == {9}
            cycle = (0, 4, 2, 1)
        covers = [p for p in permutations(cycle)
                  if all((j-i) % 10 in odd | {8, 4}
                         for i, j in zip(cycle, p))]
        assert covers == [cycle[1:] + cycle[:1]]
        assert all(sum(i % 2 == e for i in cycle) <= 3 for e in (0, 1))


def cross_cycles():
    # Verify the available induced covers for individual odd-step supports.
    for n in range(6, 32, 2):
        for s in range(1, n, 2):
            v = [0]
            while (x := (v[-1]+s) % n) != 0:
                v.append(x)
                if x in (2, n-2):
                    break
            assert len(set(v)) == len(v)
            assert sum((i+2) % n in v for i in v) <= 1
            assert any(i not in v and (i+1) % n not in v for i in range(n))


def ring_checks():
    count = 0
    for h in range(2, 12):
        for q in (2, 4, 16, 64):
            # Basis order 1, psi, ..., psi^(h-1), beta, beta psi, ...
            # beta^2=q psi, psi^h=2.
            def mul_basis(v, a, b):
                out = [0]*(2*h)
                for i, z in enumerate(v):
                    u, j = divmod(i, h)
                    p, r = divmod(u+b, 2)
                    t, k = divmod(j+a+p, h)
                    out[r*h+k] += z*(2**t)*(q**p)
                return out

            for a in (-7, -3, -1, 1, 3, 7):
                for m in (-3, 1, 3, 1+2*q*a):
                    rho = [1-m]*h + [-a]*h
                    rho[0] += 1
                    swapped = [-x for x in rho]
                    swapped[1] -= 1
                    def jump(v, i, j):
                        row = [x-y for x, y in
                               zip(mul_basis(v, 0, i), mul_basis(v, 1, j))]
                        row[i*h+1] += 1
                        return row
                    first = jump(rho, 0, 1)
                    second = jump(rho, 1, 1)
                    d = first[1]
                    assert d == 2-m+2*q*a and first[h+1] == m-2-a
                    assert jump(swapped, 0, 1)[1] == 1-d
                    assert second[1] == q*a and second[h+1] == 0
                    if max(abs(d), abs(1-d)) <= 1:
                        assert abs(d*second[h+1]-first[h+1]*second[1]) > 1
                    count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    exceptional_supports()
    cross_cycles()
    print("All 31 exceptional supports and quadratic cycles through order 30 passed.")
    print("Two-chain coefficient checks passed for", ring_checks(), "cases.")
