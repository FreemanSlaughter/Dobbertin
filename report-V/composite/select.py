"""Print the reduced index set for the optional C++ search."""
from math import gcd

for n in range(7, 1024, 2):
    divisors = [m for m in range(3, n, 2) if n % m == 0]
    if not divisors and n > 341:
        continue
    for t in range(3, n // 2 + 1):
        if gcd(t*(t-1), n) == 1 and all(
            t % m in (2, m // 2 + 1, m - 1) for m in divisors
        ):
            print(n, t)
