# Ranks of binary powers in composite degree

[Draft](ranks.pdf) · [LaTeX](ranks.tex) · [Complete table](ranks.csv)

The draft gives exact formulas on quadratic extensions for circle powers and a class of powers that are linear on subfield lines. The latter include the degree-16 unit 7399. It also derives the limiting fiber distribution for an inverse power multiplied by a cubic character. The latter family contains locally admissible nonruns with limiting rank ratio 1501/4374. This disproves the Poisson ceiling. The general comparison with W(15) for large degrees remains open.

The [seven small collisions](cubic.csv) complete the cubic-character classification. The only APN parameters in that family are m = 2 and 5. The checker verifies the two positive cases exhaustively. The witnesses are reproducible by scanning even inputs in increasing order until the first repeated derivative value, using the indicated binary modulus.

The rank CSV contains every locally admissible class in each composite degree from 4 through 24. The columns give the dimension, least exponent under rotation and available inversion, run indicator, exact binary rank and number of values attained by exactly two unordered pairs. APN powers are included. The draft has had an internal adversarial review and awaits external peer review.

## Independent verification

Run from this directory with Python 3.10 or later and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The full standard-library verifier takes several minutes. It recomputes all 26,305 rows. It also checks the printed table, subfield tests, degree-16 unfiltered maximum, example spectra, exact rational constants and explicit error bounds. It enumerates ratios on multiplicative orbits independently of the C++ implementation. Use `python3 verify.py --jobs 1` on systems without fork. For a short partial check, use `python3 verify.py --degrees 8 9 16`.

## Regeneration

The standalone C++20 generator applies the gcd and recursive subfield sieve before each large rank computation. OpenMP is optional.

```sh
mkdir -p build
g++ -std=c++20 -O3 -march=native -fopenmp census.cpp -o build/census
OMP_NUM_THREADS=8 build/census > build/ranks.csv
cmp ranks.csv build/ranks.csv
```

The existing diagnostic lab now has a filtered mode using the same header. Its original unfiltered command is unchanged.

```sh
g++ -std=c++20 -O3 -march=native -fopenmp ../code/fast_lab.cpp -o build/fast_lab
OMP_NUM_THREADS=8 build/fast_lab all_ranks 4 24 admissible > build/lab.csv
cmp ranks.csv build/lab.csv
```

To rebuild the PDF with LaTeX, use the following commands. The metadata may differ.

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build ranks.tex || exit 1
done
```
