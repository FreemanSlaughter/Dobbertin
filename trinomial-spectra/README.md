# Trinomial kernel distributions

[Read the two-page note](spectra.pdf). Every affine transformation of a three-element support preserves its kernel dimension distribution in the tested prime dimensions from 7 through 31. This is a finite result. The general statement is open here.

## Audit the tables

Use Python 3.10 or later with assertions enabled.

    python3 verify.py

The audit checks the index set of the 227 computed histograms, the support reductions covering 12,055 triples, and equality within every tested class. It compares the run ranks with the copy of [Report IV’s table](../report-IV/units/runs.csv) in runs.csv. The width-four scan also agrees with the direct small-field calculations of the [width-four note](../width-four/) in results.log.

The Python audit uses the supplied histograms. For a fresh enumeration use the C++ programs below. The two programs share finite-field and necklace routines. Their numerator calculations differ.

## Regenerate the counts

Use a 64-bit x86 Linux system with carryless multiplication, GCC with C++20 and OpenMP, and at least 4 GiB of available memory. Keep assertions enabled.

    g++ -O3 -march=native -std=c++20 -fopenmp spectra.cpp -o /tmp/dob-spectra
    /tmp/dob-spectra > new-spectra.csv
    cmp new-spectra.csv spectra.csv
    g++ -O3 -march=native -std=c++20 -fopenmp generators.cpp -o /tmp/dob-generators
    /tmp/dob-generators > new-generators.csv
    cmp new-generators.csv generators.csv

Both CSVs give the degree n, the lower terms p of the monic field modulus and the normal basis generator in the polynomial basis. Bit i encodes the coefficient of degree i. The column a gives the Frobenius generator, and t is fixed to 4 for generators.csv. Each count column gives the number of output values of that multiplicity. Both scans verify the basis conversions, input totals, and multiplicity limits.

For the paper run pdflatex -halt-on-error spectra.tex twice with TeX Live.
