# APN powers with one run

[Report V](Dobbertin-V.pdf) gives a proposed computer-assisted proof for all dimensions n ≥ 3. For the power with exponent 2^t − 1, the claimed APN lengths are 2, (n+1)/2 and n−1 in odd dimension and only 2 in even dimension. The same applies after cyclic rotation. The proof is a research draft awaiting external review. Dobbertin’s general conjecture remains open.

## Reproduce the checks

Run these commands in this directory on a system with Python 3.10 or later. Keep assertions enabled. The scripts use only the standard library.

    sha256sum -c SHA256SUMS
    bash check.sh

The first check in the script uses exact rational arithmetic to certify the covering of [0, 1/2] by 48 intervals and both numerical error bounds. The other three verify finite field identities and coverage of the index sets for n < 1024.

| Directory | Direct witnesses | Scope |
| --- | ---: | --- |
| certificates | 39,667 | Prime dimensions from 7 through 1021 |
| composite | 729 | Odd composite dimensions through 1023, with 4,928 additional prime subfield rows |
| even | 635 | Even dimensions through 1022 after the gcd and half-degree tests |

Each witness row contains n, the tail of the field modulus, t, x and y. Only y is hexadecimal. Bits give polynomial coefficients starting with the constant term in the least significant bit. The modulus is the monic degree-n polynomial with that tail. The checkers verify irreducibility and compare derivatives by cross-multiplication. These finite tests do not verify the geometric lemmas used for larger dimensions.

The C++20 generators are optional. They target x86-64 with carryless multiplication. See the composite directory for its regeneration steps. In the even directory run the following to recreate its CSV.

    g++ -O3 -std=c++20 -march=native search.cpp -o /tmp/evenrun
    python3 lengths.py | /tmp/evenrun > regenerated.csv
    cmp regenerated.csv even.csv

In the certificates directory compile find.cpp using the same flags and run the executable without arguments, redirecting standard output to a separate CSV. This larger search was already included in Report IV.

## Build the paper

From the source directory run the following twice with a recent TeX Live installation.

    pdflatex -halt-on-error apn.tex

## Uniform rank comparison

Sections 7 through 10 address ranks in prime dimensions. They give a uniform asymptotic formula and a proposed reduction of the maximum among non-APN single runs to six lengths for primes n ≥ 4,096. These lengths are 4, −3, 4/3, −1/3, 1/4 and 3/4 modulo n. Every other non-APN run has rank lower by more than 2^n / 8,000. The comparison with arbitrary supports and exact equality among the six candidates remain open here.

The check script runs certificates/rank_bound.py. It verifies four rational interval covers, the eleven-step endpoint estimate, bounds for the moment errors, the gap arithmetic and the primitive width-four list.
