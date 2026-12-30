"""Check the fixed 70-point experiment and its remaining five points."""
import csv
import json
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILES = (('groups', 'certificates1400.json', 35),
         ('phase', 'exp-certificates1400.json', 22),
         ('merged', 'merged1400.json', 5),
         ('harmonics', 'harmonic-certificates1400.json', 3))


def points(name):
    with (ROOT / name).open() as stream:
        rows = list(csv.reader(stream))
    assert rows.pop(0) == ['p', 'a', 'b', 'c', 'sign']
    values = [tuple(map(int, row)) for row in rows]
    assert len(values) == len(set(values))
    return set(values)


def check():
    assert __debug__, 'Enable assertions.'
    source = points('input1400.csv')
    assert len(source) == 70
    for p, a, b, c, sign in source:
        assert 1400 <= p < 1471 and sign in (-1, 1)
        assert all(p % i for i in range(2, isqrt(p)+1))
        assert 0 < a < b < c < p and a+b <= c
        assert max(a, b-a, c-b) <= p-c
    covered = set()
    for kind, name, size in FILES:
        rows = json.loads((ROOT / name).read_text())
        keys = {tuple(row['key'][:5]) for row in rows}
        assert len(keys) == len(rows) == size
        assert keys <= source and not keys & covered
        covered.update(keys)
    remaining = points('remaining1400.csv')
    assert source-covered == remaining and len(remaining) == 5
    print('Experiment has 65 certified points and 5 remaining points.')
    return source, remaining


if __name__ == '__main__':
    check()
