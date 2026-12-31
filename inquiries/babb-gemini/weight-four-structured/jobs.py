"""Generate input for search.cpp. No certificate file is read."""

from verify import cases, first_tail


def jobs():
    for n, t, kind in cases():
        if kind != "witness":
            continue
        d, ell, b, s = min(
            (3**e * (1 + 2 ** ((h * e) % n)), e, h, (h * e) % n)
            for e in range(1, 8)
            for h in (t, n - t)
        )
        yield d, n, t, first_tail(n), ell, b, s


if __name__ == "__main__":
    for _, *job in sorted(jobs(), reverse=True):
        print(*job)
