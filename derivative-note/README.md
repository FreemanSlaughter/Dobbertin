# Polynomial decomposition of binary power derivatives

[Read the self-contained note](derivatives.pdf) or start with [the LaTeX source](derivatives.tex).

The note classifies proper decompositions over the algebraic closure of the polynomial \(G_d\) defined by \(G_d(X^2+X)=X^d+(X+1)^d\) for \(d=sl+1\), \(s=2^e\ge4\), and odd \(l>1\). The decomposable cases are exactly \(d=(s^{2j+1}+1)/(s+1)\) with \(j\ge2\). The inner factor is a translated Kasami derivative. The proof of this classification is independent of the computations.

For prime \(n\ge7\) with \(\sqrt{2^n}\ge32((d-1)/2)^3\), the note gives a strict rank comparison with exponent 15 for the decomposable family and for indecomposable degrees with alternating or symmetric geometric monodromy. The finite certificates cover every \(1<d\le4095\) congruent to 1 modulo 4 outside the Gold and Kasami integers, subject to that same field-size condition.

This is a research draft. The group criterion does not settle all larger indecomposable degrees. The field-size restriction remains, and neither the general extremal-rank conjecture nor Dobbertin's conjecture is settled.

## Build the PDF

Run the following commands from this directory with a standard TeX Live installation.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error derivatives.tex
pdflatex -interaction=nonstopmode -halt-on-error derivatives.tex
~~~

The main file loads decompose.tex, wild.tex, primitive.tex, counting.tex and finite.tex. The bibliography is in the main file.

## Reproduce the finite checks

Python 3.10 or later suffices. No external packages are required. Run with assertions enabled.

~~~sh
python3 -B verify.py
~~~

The expected output is in verification.log. A full replay took about 36 seconds on the test machine. The program performs three checks.

1. It verifies six composition identities in the polynomial ring using binary expansions of the original derivatives.
2. It independently scans 2,958 proper degree splits with odd outer degree below the indicated cutoff. The proof in the paper handles even outer degrees.
3. It classifies all 1,023 even degrees below 2,048 by the tests in the last section, then recomputes and verifies the remaining 55 Frobenius certificates.

The certificate file certificates.csv has columns m, P, prime and lengths. Here m is \((d-1)/2\), P encodes a binary polynomial with bit \(i\) equal to the coefficient of \(Z^i\), prime is the length of the cycle isolated by taking a power, and lengths lists the Frobenius cycle lengths with repetitions. The module cycles.py uses binary polynomial arithmetic and distinct-degree factorization. It is adapted from the fourth report.

To regenerate the CSV, run the following command. It searches the small irreducible polynomials in increasing bit encoding and overwrites the file. Ordinary verification only reads the supplied file.

~~~sh
python3 -B verify.py build
~~~
