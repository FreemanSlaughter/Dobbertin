"""Finite interval parity check and GF(2^10) direct check. Python 3."""
tests = (1, -5, 7, -11, 13, 19)
def survivors(m):
    q = 1 << m
    M, A = q + 1, q//8 - 1
    def residue(y, i):
        return y*(-2)**i
    boundaries = {(residue(y, j) + shift) % M
                  for y in tests for j in range(m) for shift in (-A, A+3)}
    def passes(d, y):
        return sum((residue(y, i)-d+A) % M <= 2*A for i in range(m)) % 2
    return [d for d in boundaries if all(passes(d, y) for y in tests)]

# X^10 + X^3 + 1 is irreducible, as witnessed by order 1023 of X.
powers = [1]
for i in range(1023):
    z = powers[-1] << 1
    powers.append(z ^ (1033 if z & 1024 else 0))
assert powers[-1] == 1 and set(powers[:-1]) == set(range(1, 1024))
apn=[]
for d in range(11, 1023, 31):
    f = [0]*1024
    for i, z in enumerate(powers[:-1]):
        f[z] = powers[d*i % 1023]
    if len({f[x] ^ f[x+1] for x in range(0, 1024, 2)}) == 512:
        apn.append(d)
assert apn == [135, 228]
print("m=5: only 135 and 228")
for m in range(7, 44, 2):
    remaining = survivors(m)
    assert not remaining, (m, remaining)
    print("m=%d: no center" % m)
