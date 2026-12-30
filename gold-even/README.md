# Gold powers on the trace-one half

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](even.pdf) · [LaTeX source](even.tex) · [Verifier](audit8.py) · [Check log](audit8.log)

For $n=8m$, let $N$ be the relative norm to the field of order $2^m$. The draft proves that $x^{2^b+1}N(x)^a$, extended by zero, is APN exactly when $2^m-1$ divides $a$ and $\gcd(b,n)=1$. Together with [Gold powers on multiplicative subgroups](../gold-cycles/) and [Returns to corners of a Gold cycle](../gold-returns/), this classifies these exponents in every relative degree at least eight.

More generally put $n=2r$ and $h=(2^n-1)/\gcd(2^n-1,d-2^b-1)$. Normalize $b$ to $[0,r]$ by an output Frobenius as in the paper. For $h>1$ dividing $2^r-1$ and $b\ne r-1$, the bound $n\ge6\log_2 h+66$ excludes APN. This proof uses one power condition on $x^{2^r}=x+1$. For the missing bit position in relative degree eight, a tower of quadratic extensions leads to contradictory trace tests.

These results apply to selected exponent classes. They leave the unrestricted conjecture open.

## Check the finite step

Keep [gold-cycles](../gold-cycles/) next to this directory. The checker imports its functions for integer roots and standard exponents. It uses the [prior classifications](../RESULTS.md) for subfields of dimensions 8, 12, 16 and every subsequent multiple of four through 68. It checks the estimates for $2\le m\le32$ and rules out 1,795,492 remaining shifts by restriction to dimension $4m$.

Run in this directory using Bash and Python 3.9 or newer.

~~~bash
set -eo pipefail
sha256sum -c SHA256SUMS
python3 -B audit8.py | cmp - audit8.log
~~~

## Check the trace construction on examples

The optional [sample program](trace_examples.py) constructs 18 collisions for the exceptional bit position $b=4m-1$ using the quadratic tower. It verifies each by direct powering with separate arithmetic. The rows of [trace_examples.log](trace_examples.log) are $m,a$, the binary polynomial tail, and witnesses $x,y$ in decimal. The field modulus is $Z^{8m}$ plus the tail, with the low bit standing for the constant coefficient. These checks cover selected shifts in dimensions from 72 to 248.

~~~bash
set -eo pipefail
python3 -B trace_examples.py | cmp - trace_examples.log
~~~

Build the draft by running the following command twice.

~~~bash
pdflatex -halt-on-error even.tex
~~~
