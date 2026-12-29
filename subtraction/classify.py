"""Apply Corollaries 5 and 6 of Subtracting a moving power of two."""
import argparse
from math import gcd


def decide(m, b, n):
    if m < 3 or m % 2 == 0 or not 0 <= b < n:
        raise ValueError("Require odd m >= 3 and 0 <= b < n.")
    regimes = [(210, 32), (30, 36), (6, 69)]
    if not any(gcd(n, d) == 1 and n >= ((2*m+16)**k).bit_length()
               for d, k in regimes):
        return "outside theorem range"
    # The strict comparison 2^n > (2m+16)^k uses integers throughout.
    def positive(c):
        if c <= 1:
            return None
        j = ((c-1) & -(c-1)).bit_length()-1
        if j < 1 or gcd(j, n) != 1:
            return None
        if c == 1+(1 << j):
            return "Gold"
        if c == 1-(1 << j)+(1 << (2*j)):
            return "Kasami"
        return None

    if b <= m.bit_length():
        c = m - (1 << b)
        c //= c & -c
        if c == -1:
            return "inverse"
        if family := positive(c):
            return family
    if b == n-1 and (family := positive(2*m-1)):
        return family
    if 0 < 2*b-n <= m.bit_length() and m == 1+(1 << (2*b-n)) and gcd(b, n) == 1:
        return "Kasami"
    return "not APN"


def check():
    # Independent check of standard-family membership for complete position
    # ranges. This does not certify failure for nonstandard powers.
    checked = found = 0
    for n in [149, 167, 197, 229, 257, 307, 343, 385]:
        mask = (1 << n)-1
        reps = {-1, (1 << (n//2))+3,
                (1 << (n//2))+(1 << (-pow(4,-1,n) % n))-1}
        if n % 5 == 0:
            reps.add(sum(1 << (i*(n//5)) for i in range(1,5))-1)
        for j in range(1,n):
            if gcd(j,n) == 1:
                reps.update([1+(1<<j), 1-(1<<j)+(1<<(2*j))])
        reps.update({pow(d,-1,mask) for d in reps if gcd(mask,d) == 1})
        standard = {(d << j) % mask for d in reps for j in range(n)}
        for m in range(3,256,2):
            if decide(m,0,n) == "outside theorem range":
                continue
            for b in range(n):
                ok = decide(m,b,n) != "not APN"
                if ok != ((m-(1<<b)) % mask in standard):
                    raise AssertionError((m,b,n,ok))
                checked += 1
                found += ok
    print(f"{checked} in-range triples, {found} standard occurrences, no disagreement.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("values", type=int, nargs="*", metavar="INTEGER")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        check()
    elif len(args.values) == 3:
        print(decide(*args.values))
    else:
        parser.error("supply m b n or --check")
