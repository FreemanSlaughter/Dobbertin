# Half-Frobenius powers in odd dimension

[Read the draft](half.pdf) · [LaTeX](half.tex) · [Finite section](finite.tex) · [Witnesses](witnesses.csv)

For \(1+mT\), \(\ell=2\) and positive odd \(m\), Theorem 1 gives the Gold case at one, a pair of shift-exchanged components at three (Welch), and a geometric exclusion with an explicit threshold at every \(m\ge5\).

The final section classifies \(1+m2^{(n+1)/2}\) for all odd \(n\ge3\) and odd \(5\le m\le31\). At \(m=5\) the cutoff is 36 and the only APN dimensions are 5 and 7. The search rotates the output to work with \(m+2^{(n-1)/2}\). Verification uses the original exponent.

## Independent verification

Run the following from this directory with Python 3.10 or newer and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier checks 14 coefficient bounds, 36 exhaustive positive cases, 315 collision witnesses and the symbolic Welch identities. It uses only the Python standard library. Each CSV row gives `m,n,tail,x,y` in decimal. Bit i is the coefficient of the ith monomial. The modulus is the sum of the degree-n monomial and the tail. The verifier checks irreducibility, distinctness of the two pairs and equality of the derivatives. The Betti bounds are computed both from the original Wan–Zhang coefficients and from their shifted generating series.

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
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build half.tex || exit 1
done
```

The proof has had an internal adversarial review. External peer review is pending.
