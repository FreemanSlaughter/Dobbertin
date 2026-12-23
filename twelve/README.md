# Twelve consecutive binary positions

[The supplement](twelve.pdf) extends the bounded-support result of [Report IV](../report-IV/Dobbertin-IV.pdf). In every odd prime dimension it covers exponents whose support, after the stated equivalences, fits inside twelve consecutive cyclic positions. The last paragraph combines this with [Report III](../report-III/Dobbertin-III.pdf) to obtain the larger of twelve and the integer part of n/4.

The argument uses [Report V](../report-V/Dobbertin-V.pdf) for single runs and the [derivative note](../derivative-note/derivatives.pdf) for even-degree quotient polynomials. It remains a research draft.

## Reproduce the new finite checks

Run the following from this directory with Python 3.10 or later and assertions enabled.

    python3 verify.py

The verifier expects all 6,126 new rows of bounded.csv, checks the binary field moduli and recomputes the derivative on both inputs. Each row gives the dimension n, exponent d, lower terms p of the monic modulus, and two inputs x and y. Integers encode binary polynomials with the constant coefficient in the least significant bit. The verifier also checks the numerical large-field bounds. Follow the links above for the earlier steps.

## Optional regeneration

Compile with a recent GCC on x86-64 with carryless multiplication and OpenMP, then run the executable without arguments.

    g++ -O3 -std=c++20 -march=native -fopenmp bounded.cpp -o /tmp/bounded12
    /tmp/bounded12 > regenerated.csv
    cmp regenerated.csv bounded.csv

For the paper run pdflatex -halt-on-error twelve.tex twice with TeX Live.
