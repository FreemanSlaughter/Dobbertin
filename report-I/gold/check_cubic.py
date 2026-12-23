"""Check the orbit counts for the cube lift proof using integers only."""


def count(m, r, k):
    n = (1 << m) + 1
    result = 0
    for i in range(m):
        b = (k << i) % n
        j = min(b, n - b)
        if 0 < j <= r and (r - j) % 4 in (0, 1):
            result += 1
    return result


def candidates(m):
    q = 1 << m
    ks = range(1, q // 2 + 1) if m < 6 else (1, 3, 5, 7, 9, 15)
    return [r for r in range(-1, q // 2 - 1)
            if all(count(m, r, k) % 2 == (m % 2) * (r % 4 >= 2) for k in ks)]


if __name__ == '__main__':
    for m in range(2, 17):
        got = candidates(m)
        expect = [0] if m % 2 else ([-1, 0] if m == 2 else [-1, 0, 2, (1 << (m - 1)) - 2])
        print(m, got)
        assert got == expect
