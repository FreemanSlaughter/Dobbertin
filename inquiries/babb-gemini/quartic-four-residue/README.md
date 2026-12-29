# Four distinct residues in weight four

The [paper](four.pdf) treats four rational positions
$\{0,a/e,b/e,c/e\}$ modulo $n$, with $0<a<b<c$,
$\gcd(e,a,b,c)=1$, $e\ge2$, $\gcd(n,e)=1$, and $n>14e+6c$.

* **Theorem 2** excludes every denominator from 2 through 128 in prime
  and composite dimensions.
* **Theorem 1 and Corollary 6** show that APN requires $a<2e$,
  $\gcd(a,e)=1$, $b-a=ka$ and $c-a=la+te$, with $0<k<l$
  and $t\in\{0,1,2\}$. A weighted norm bounds the difference
  $2^{(c-a)/e}-2^{(b-a)/e}$ by $3+2^{1+a/e}$.
* **Theorem 7** forces $k\le3$ for $e\ge25$. Its proof connects
  components of the collision variety by changing a set of ratios
  on a circle.

The arguments use [Weight four at infinity](../quartic-infinity/),
[Three residues in weight four](../quartic-three-residue/) and
[Four-term progressions](../quartic-progressions/). The finite tests
in this directory operate independently of the companion scripts.

## Verification

Run these commands here with Python 3.10 or newer, standard library
only, with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier reconstructs the sieve using power traces, polynomial
division and exact integer arithmetic. It checks 601,811 gap pairs,
2,899 candidate triples, 562 paths on the zero fiber, 15,184 schedules
for the ratios and 58,186 pairs of Betti formulas. The proof for
arbitrary denominators in the stated reductions is in [four.tex](four.tex)
and its included sections.

[sieve.csv](sieve.csv) lists the partition at each denominator.
Section 8 of the paper defines all seven tests.
[paths.csv](paths.csv) has one row for each use of the final test.
The modulus and two shift parameters determine the torus path.
A nonzero multiplier gives the interval construction for the binary
path. Otherwise the record contains a bit mask, the site making
only row zero monochrome, and the sequence of sites to change.

## Rebuilding

The independent generator uses adjugate identities. Both Python
programs use at most six workers by default. Set the environment
variable JOBS to 1 to request a single worker.

~~~sh
mkdir -p build
(cd build && python3 ../generate.py)
cmp build/sieve.csv sieve.csv
cmp build/paths.csv paths.csv
~~~

For the PDF use TeX Live with pdfLaTeX. Exact bytes require matching
TeX and font versions.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build four.tex
done
cmp build/four.pdf four.pdf
~~~
