# An odd offset and a fractional Frobenius

[Read the draft](offset.pdf) · [LaTeX](offset.tex) · [Finite section](finite.tex) · [Witnesses](witnesses.csv)

For every odd \(m\ge3\) and \(\ell\ge2\), Theorem 1 shows geometric irreducibility of the nontrivial collision space for \(m+T\). The draft gives a threshold, a formula for every derivative multiplicity up to a square-root error and a rank comparison with the run of length four. The case \(m=3,\ell=2\) has limiting rank ratio \(77/240\), strictly above the proposed Poisson ceiling.

The last section classifies \(m+2^{(n+1)/2}\) for all odd \(n\ge3\) and odd \(3\le m\le31\). Both \(m=7\) and \(m=11\) are APN exactly at 5 and 7. The improved cutoffs are 34 and 38. The CSV also covers the longer original bounds 115 and 123 for these two offsets.

## Independent verification

Run the following from this directory with Python 3.10 or newer and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier checks 15 coefficient bounds, 28 exhaustive positive cases, 346 collision witnesses, the two displayed rank thresholds, the coefficient 77/240 and specializations of the shift sign. It uses only the Python standard library. Each CSV row gives `m,n,tail,x,y` in decimal. Bit i is the coefficient of the ith monomial. The modulus is the sum of the degree-n monomial and the tail. The verifier checks irreducibility, distinctness of the two pairs and equality of the derivatives. The Betti bounds are computed both from the original Wan–Zhang coefficients and from their shifted generating series.

## Optional regeneration

The two half-Frobenius packages carry the same dual-orientation search source so each can be used on its own. The generator requires GCC or compatible C++20 on x86-64 with PCLMULQDQ. It generalizes the arithmetic and recurrence in the repository's `templates/find13.cpp`. The task list takes only coefficient, dimension and modulus from the CSV and adds an orientation. Search failure supplies no evidence for a positive case.

```sh
mkdir -p build
g++ -O3 -march=native -std=c++20 search.cpp -o build/search
python3 verify.py --tasks > build/tasks
(head -1 witnesses.csv && build/search < build/tasks) > build/regenerated.csv
cmp witnesses.csv build/regenerated.csv
```

To rebuild the PDF with LaTeX installed, use the following commands. Metadata can change on recompilation.

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build offset.tex || exit 1
done
```

The proof has had an internal adversarial review. External peer review is pending.
