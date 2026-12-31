#!/usr/bin/env python3
"""Run the optional C++ search on the specified finite schedule."""
import csv
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BUILD = HERE / 'build'
# Each row specifies ell, trial increment z and s, independently of x,y.
JOBS = {
    (79, 29): [(10, 6, 1), (9, 2, 2), (8, 24, 3), (12, 8, 1), (11, 2, 1)],
    (83, 149): [(12, 14, 1), (11, 10, 1)],
    (89, 105): [(11, 3, 1), (11, 2, 2), (12, 14, 1)],
    (97, 65): [(13, 10, 1)],
}


def run():
    BUILD.mkdir(exist_ok=True)
    output = csv.writer(sys.stdout, lineterminator='\n')
    output.writerow(['n', 't', 'ell', 's', 'tail', 'z', 'x', 'y'])
    for (degree, tail), rows in JOBS.items():
        compiled = set()
        for ell, z, s in rows:
            bits = 5 if s >= 3 else 4
            executable = BUILD / f'search-{degree}-{bits}'
            if bits not in compiled:
                subprocess.run(
                    ['g++', '-std=c++20', '-march=native', '-O3', '-Wall', '-Wextra',
                     f'-DDEG={degree}', f'-DTAIL={tail}', f'-DPACKED_BITS={bits}',
                     str(HERE / 'search.cpp'), '-o', str(executable)], check=True)
                compiled.add(bits)
            answer = subprocess.check_output(
                [str(executable), str(ell), str(z), str(s)], text=True)
            n, t, modulus, x, y = answer.strip().split(',')
            if int(n) != degree or int(modulus) != tail or int(x, 16) ^ int(y, 16) != z:
                raise ValueError("Unexpected search output")
            output.writerow([n, t, ell, s, tail, z, x, y])
            sys.stdout.flush()


if __name__ == '__main__':
    run()
