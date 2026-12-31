# Two coprime shifts in weight four

[Research draft](grid.pdf) · [LaTeX](grid.tex) · [Collision certificates](certificates.csv)

Let p and q be distinct odd primes, n = pqh, and u,v positions of orders p,q in the additive group of residues modulo n. The support {0,1,u,v} is never APN for h ≥ 9pq. For orders 3 and 5 it is never APN for any h ≥ 1.

This family occurs in the [two-subfield reduction](../weight-four-reduction/). The proof constructs a geometrically irreducible component of the collision equations using a sequence of smooth binary points joined by lines. After descent to the base field an explicit point count gives the threshold. For orders 3 and 5, restriction to subfields leaves 88 cases. The largest is in degree 1,875.

## Verification

Use Python 3.10 or newer in this directory with assertions enabled. The verifier uses only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

In addition to checking the counting constants and the exceptional 21-row matrices the verifier evaluates four original power values per row. The CSV encodes only witnesses. Verifying them needs no assumption on the completeness of the search.

All entries are decimal integers, and bit k of a binary field element represents the coefficient of Tᵏ. Each (h,i,j) specifies degree 15h and positions u = 5h(2i mod 3) and v = 3h(2j mod 5).

* In 22 plain rows `p=0`. The next four fields give the low part of a binary modulus, its degree m dividing 15h and the two inputs x,y.
* In 66 tensor rows `p=3` or `p=5` is the first extension degree, and `tail` gives the low part of a binary modulus of degree h. The six remaining fields encode f,a,g,b,ν,z in consecutive h-bit blocks, constant coefficient first. Use the field H of order 2ʰ and the algebra H[U,V]/(f(U),g(V)). The inputs are x = a(U)b(V)+ν(V) and y = x+z(V). The verifier checks both relative moduli, of degrees p and 15/p. These coprime degrees give a field.

## Optional regeneration

The C++20 program uses PCLMULQDQ on x86-64. The Python generator searches small relative extensions by linear algebra and rational iteration, as derived in the paper. Allow several minutes for a full regeneration.

```sh
mkdir -p build
g++ -O3 -std=c++20 -mpclmul -march=native small.cpp -o build/small
build/small >build/seeds
python3 generate.py <build/seeds >build/regenerated.csv
cmp certificates.csv build/regenerated.csv
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build grid.tex || exit 1
done
```

PDF metadata can vary across builds. These results have undergone internal adversarial review. External peer review is pending.
