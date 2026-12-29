# One moving bit

These are two proposed proofs. The general Dobbertin conjecture remains open.

## Eleven plus one moving bit

[Read the paper](eleven.pdf) · [Source](eleven.tex) · [Arithmetic verifier](verify.py) · [Collision witnesses](witnesses.csv) · [Chain verifier](check_chain.py)

For $n\ge12$ and $0\le t<n$, the proposed classification for $X^{11+2^t}$ on $\mathbb F_{2^n}$ leaves exactly $t=0$ and, in odd dimension, $t=1$. These give the Gold and Kasami powers $12$ and $13$. Consequently, no weight-four APN support in these dimensions contains a cyclic translate of $\{0,1,3\}$.

The following are the additional positions in small dimensions. The labels identify a standard family up to rotation and inversion when available, using the [spectrum survey](../closing/spectra.csv).

| Dimension | Additional positions | Family labels in order |
|---:|---|---|
| 5 | 2, 3, 4 | Inverse, Welch, Inverse |
| 7 | 2, 4, 5, 6 | Gold, Gold, Gold, Niho |
| 9 | 3, 4 | Welch, Welch |
| 11 | 5 | Kasami |

Appendix A gives a small certificate for the geometric component used in the proof. Just 42 polynomials over $\mathbb F_{128}$ cover every length $\ell\ge2$ and every signed twist, including zero. The proof uses the [integer estimate](../../../report-III/source/geometry.tex) and the [closed fixed-point argument](../../../subtraction/closed.tex) in Slaughter's drafts. The geometric steps are open for review. The more general monodromy calculation below is unnecessary for this particular coefficient.

The verification accounts for all **125,249** positions in dimensions 2 through 500. It scans all field pairs in each dimension through 16. Above that it uses subfield restrictions, gcd tests, and arithmetic bounds, with **349 explicit derivative collisions** in the remaining cases. The highest dimension needing a witness was 141. The argument for $n>500$ is analytic. This scope concerns one family of exponents.

## A general odd coefficient

[Read the paper](all-degrees.pdf) · [Source](all-degrees.tex) · [Inequality checks](check_bounds.py)

For odd $m\ge3$ and $n>72\log_2(2m+4)$ the proposed result extends the [three tests](../../../positions/positions.tex) for $m+2^t$ to **every** $n$ in range, including even and composite dimensions. The only surviving powers are Gold, Kasami or Welch up to rotation. The theorem on page 1 states the necessary and sufficient index and position conditions.

Review should focus on three places.

* [The closing polynomial](../closing/chain.md) separates critical images without assuming that the twist and chain length are coprime. This is needed for the two and three conjugate rows.
* [The exact half](../closing/half.md) selects a swap-invariant component using a simple tangent factor. At the [exact third](../odd-degrees.md) the residual initial form is linear for $m\equiv1\pmod4$ and cubic otherwise. Each argument gives a third invariant component. There can be more, as [the example with $m=7$](../review/moving-bit.md) shows.
* The proof uses the entire closed collision space. This gives the smaller row degrees in the Betti bound. The treatment of intersections follows the argument in [Slaughter's subtraction draft](../../../subtraction/closed.tex).

## Verification

From this directory use Python 3.10 or newer with assertions enabled. These checks use the standard library only.

~~~sh
python3 -B check_chain.py
python3 -B verify.py
python3 -B check_bounds.py
python3 -B ../closing/check_half.py
python3 -B ../check_odd.py
~~~

The first two checks suffice for the computation in the eleven paper. The last three check numerical inequalities and sample the local expansions in the general paper. No script verifies all the mathematical arguments.

Rebuild the PDFs with a TeX installation including Latin Modern and microtype.

~~~sh
mkdir -p build
for paper in eleven all-degrees
do
    pdflatex -halt-on-error -output-directory=build "$paper.tex"
    pdflatex -halt-on-error -output-directory=build "$paper.tex"
done
~~~

## Optional witness search

The [C++ search](search.cpp) adapts the moving-offset search in the parallel Joshua Babb and Gemini worktree, where the nearby cases $7+2^t$ and $13+2^t$ were being studied. The new recurrence uses the degree-five derivative polynomial for 11 and allows a zero closing residue. The verifier uses direct field multiplication and exponentiation independently. It also checks that every field modulus in the table is irreducible.

To reproduce the search on an x86-64 host supporting PCLMUL, run the following with a C++20 compiler. The full search is substantially slower than verification.

~~~sh
mkdir -p build
g++ -O3 -std=c++20 -march=native search.cpp -o build/hunt
python3 -B verify.py --jobs > build/jobs
echo 'm,n,t,tail,x,y' > build/generated.csv
build/hunt < build/jobs >> build/generated.csv
cmp witnesses.csv build/generated.csv
~~~

Each input row contains the six decimal integers $m,n,t,c,\ell,s$, with $\ell t\equiv s\pmod n$. An output row encodes the modulus as $Z^n+c(Z)$ with decimal bit mask $c$. The last two fields are hexadecimal field elements. The search is a way to find individual collisions. Failure to find one would say nothing about APN.
