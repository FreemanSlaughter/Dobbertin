"""Arithmetic checks for the final scalar step. Standard Python 3.10+."""
from collections import defaultdict
from itertools import combinations_with_replacement

if not __debug__:
    raise SystemExit("Enable assertions")


def packet():
    before = (9, 118, 9)
    increments = (3, 9, 6)
    after = tuple(a+b for a, b in zip(before, increments))
    assert before[0] == before[2] == (127 - before[1])
    assert after == (12, 127, 15)
    gain = sum(v.bit_count() for v in after) - sum(v.bit_count() for v in before)
    cost = sum(v.bit_count() for v in (1, 2, 1))
    assert gain == 4 > cost == 3
    print("Complementary packets", before, "->", after, "gain", gain, "cost", cost)


def normalized_products():
    for ell in range(1, 17):
        def basis(exponents):
            result = [0]*ell
            for exponent in exponents:
                q, r = divmod(exponent, ell)
                result[r] += 2**q
            return tuple(result)
        by_product = defaultdict(list)
        for u,v in combinations_with_replacement(range(6*ell+1), 2):
            # 0 labels the stripped factor 1, positive u labels (1+theta^u).
            terms = (0,) if not v else (0,v) if not u else (0,u,v,u+v)
            by_product[basis(terms)].append((u,v))
        for j in range(1, 3*ell+1):
            expected = {(j,j)}
            if j == ell:
                expected.add((0,3*ell))
            assert set(by_product[basis((0,j,j,2*j))]) == expected
    print("Stripped products checked through ell = 16, J <= 3 ell, u,v <= 6 ell")


def separated_multiplier():
    for denom in range(1, 128, 2):
        length = 12
        while pow(2,length,denom) != 1 % denom:
            length += 1
        h = sum(1 << (i*length) for i in range(denom))
        assert h % denom == 0 and h.bit_count() == denom
        for c in [1, 3, 7, 2026, 4095]:
            assert (h*c).bit_count() == denom*c.bit_count()
    print("Separated clearing multipliers checked through odd denominator 127")


if __name__ == '__main__':
    packet()
    normalized_products()
    separated_multiplier()
