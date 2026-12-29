# A shortest cycle of arbitrary order

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](cycle.pdf) · [LaTeX](cycle.tex) · [Search](hunt.py) · [Counts](counts.txt) · [Witnesses](hunt.csv.xz)

Put θ = 2^(1/ℓ), S = θ^u, where u is positive and coprime to ℓ. The two results concern shift stability of fixed ratios. By the [fixed point estimate](../paths/) each stable ratio fails APN in sufficiently large dimensions coprime to the order, subject to the unit denominator condition.

* For ℓ ≥ 5 take the coefficients of the ratio or its inverse in the S basis. Suppose their denominators are odd, the constant is 1 modulo 2^u, the linear coefficient is odd and the remaining coefficients are even. Only 1 + S in that orientation escapes.
* For ℓ ≥ 3 and every rational c with odd numerator and denominator the ratio 1 + cS is stable precisely when c differs from one.

The first proof selects a separation of two critical rows by inspecting three supports. Section 4 handles a family where adjacent comparisons fail simultaneously. Section 5 constructs a curve linking the smooth points for the second result. The arguments extend the [cubic proofs](../cubic/) and do not use the finite search.

## Searching for counterexamples

The last derivative calculation in Section 4 needs a separate argument when (A + 1)/T = A + m. We specialize the corresponding ratio (A + S²)/(A + S), with A = (1 − mT)/(T − 1), m = 2^u and T = 2^h. The finite tests use S = 2^j.

* At every prime n from 5 through 31 take 1 ≤ u ≤ 9, 1 ≤ h ≤ 8 and every 1 ≤ j < n.
* At n = 37, 41, 43 take 5 ≤ ℓ ≤ 13, 1 ≤ u ≤ 5 coprime to ℓ, 1 ≤ h ≤ 4 and j = u/ℓ modulo n.

The [table](counts.txt) separates undefined denominators, nonunits, known powers and the identity. Each remaining distinct pair (n,d) has a derivative collision. Each decimal record is n,d,x,y in the polynomial basis with the modulus tails in [verify.py](../residuals/verify.py). The verifier independently tests irreducibility, disjointness of the pairs and equality of the two derivatives. No new APN power occurred.

## Reproduction

Run in this directory with Python 3.10 or later and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 -B hunt.py | cmp - counts.txt
pdflatex -halt-on-error cycle.tex
pdflatex -halt-on-error cycle.tex
~~~

To regenerate the records on a machine with carryless multiplication use the existing [finder](../intervals/hunt.cpp).

~~~sh
g++ -std=c++20 -O3 -march=native ../intervals/hunt.cpp -o /tmp/cycle-hunt
python3 -B hunt.py /tmp/cycle-hunt
~~~
