# The sign on translation pairs

[Paper](letters.pdf) · [LaTeX source](letters.tex) · [Branch certificate](branch.csv)

For odd A,B at least three, take exponents A−B·2^t or −B+A·2^t
where ℓt ≡ u modulo n, ℓ ≥ 3, u ≥ 1, gcd(ℓ,u) = gcd(ℓ,n) = 1.
The paper treats J ≥ 4 in the notation of
[Mixed block inertia](../mixed-block-density/).
Combined with [Flip parity](../mixed-block-flips/) for J = 2, it gives
a finite procedure for the last two moments of the derivative histogram
in both orders. The main term has period dividing two.

- Theorem 1 determines the geometric sign on translation pairs for
  q = 2^u ≥ 8. For q = 4 it reduces to a finite set of local calculations
  for each fixed input.
- Corollary 2 gives the moments and the full main term.
  Proposition 3 gives the arithmetic sign by rational traces when
  the geometric sign vanishes.
- The final corollary uses one increasing branch for A = 5, B = 3,
  ℓ = 5, u = 2. It gives N = 14,606 and terminal moments
  a_(N−1) = 1 and a_N = 1 + (−1)^n.

The general symbolic procedure uses finite-dimensional algebras over
rational function fields and may require large elimination steps.
The executable code covers the stated branch certificate and consistency
checks. It does not implement the general elimination algorithm.

## Reproduction

Run from this directory using Python 3.10 or later with assertions
enabled, a standard pdfLaTeX installation, and GNU coreutils.
The two Python programs use only the standard library.

```sh
sha256sum -c SHA256SUMS
mkdir -p build
python3 generate.py > build/branch.csv
cmp branch.csv build/branch.csv
python3 verify.py
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for i in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build letters.tex > "build/pass-$i.txt" || exit 1
done
```

The ten records in `branch.csv` store binary expansions as hexadecimal
integers. The coefficient of degree i is bit i, starting at bit zero.
The last record instead encodes pole orders. The generator iterates
unit roots and uses residues for local traces. The checker substitutes
in the original equations and obtains the traces by expanding in a
free basis over the parameter ring. It independently tests 1,632
quadratic transfers, 110,592 threshold settings and 939 ordering signs.

The proof also uses [Forward order](../mixed-block-forward/),
[Reverse order](../mixed-block-reverse/) and
[Derivative densities from secants](../../../density/).
