# Short relations for weight-four APN powers

[Research draft](prime.pdf) · [LaTeX](prime.tex) · [Exact arithmetic](verify.py)

For a prime degree n, translate a weight-four support to {0,i,j,k}. If the power is APN, there are two independent integer vectors (c,u,v,w) with all four coordinates of absolute value at most 16,384 and c+ui+vj+wk ≡ 0 modulo n. Independence is over the rationals.

At most O(n) of the ordered triples can therefore be APN, a proportion O(1/n²). The theorem reduces large prime degrees to a finite collection of families with at most one moving parameter. The implied constant is large and the remaining families are open.

The proof constructs shift-stable geometric components in two ways. One coloring uses the three roots of X³+X+1. Two other constructions use binary entries, including a change of Frobenius powers to recover enough nonzero derivatives. Approximation on a four-dimensional torus supplies the required positions. The draft includes the fixed point argument and the explicit bound on the Betti numbers.

## Verification

Use Python 3.10 or newer in this directory with assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier uses only the standard library. It enumerates the balanced coefficient lists and both signs, checks the residues and approximation errors by exact arithmetic and compares the two Betti formulas on 175 degree lists. It also checks the affine inequalities at the vertices of the parameter region in the change of variables and tests the two rounds of Jacobian elimination on 822 scaled configurations. The analytic proof covers the full region. No collision search is required.

## Rebuild

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build prime.tex || exit 1
done
```

PDF metadata can differ between builds. The draft and verifier have undergone internal adversarial review. External peer review is pending.
