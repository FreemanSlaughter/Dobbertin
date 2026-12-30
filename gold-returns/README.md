# Returns to corners of a Gold cycle

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](returns.pdf) · [LaTeX source](returns.tex) · [Verifier](audit9.py) · [Check log](audit9.log)

For $h=(2^n-1)/\gcd(2^n-1,d-2^b-1)>1$, the draft excludes $x^d$ from APN whenever $n\ge 8\log_2 h+42$. It also classifies all powers $x^{2^b+1}N(x)^a$ for relative norms of degree at least nine. For $n=km$ and $k\ge9$, the map extended by zero is APN exactly when $2^m-1$ divides $a$ and $\gcd(b,n)=1$. These are results about restricted exponent classes in arbitrarily large dimensions.

The supplement uses [Gold powers on multiplicative subgroups](../gold-cycles/), which gives the complementary bound $9\log_2 h+33$ and settles relative degrees at least ten. The new proof bounds the exceptional characters in degree $l+1$ for an order-$l$ root of Frobenius. The key is to test whether words in four affine maps can return to a corner. The order-three argument is theoretical. In the final calculation at relative degree nine, only 24 pairs of field degree and bit position require the word test for higher orders.

## Verification

Keep the sibling folder [gold-cycles](../gold-cycles/) in place. The checker imports its functions for the earlier inequalities and the standard exponent lists. The finite step uses [earlier dimension classifications](../RESULTS.md) for degrees 3 through 20 and 21, 27, 33 and 39. Run from this directory with Bash and Python 3.9 or newer.

~~~bash
set -eo pipefail
sha256sum -c SHA256SUMS
python3 -B audit9.py | cmp - audit9.log
~~~

To verify the relative degrees above nine, also run the checks in [gold-cycles](../gold-cycles/). To rebuild the paper, run the following command twice.

~~~bash
pdflatex -halt-on-error returns.tex
~~~
