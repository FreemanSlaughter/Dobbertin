# Digital discrepancy of binary powers

[Paper](discrepancy.pdf) · [Source](discrepancy.tex) · [Verifier](verify.py) · [C++20 search](search.cpp)

Throughout the paper the exponent is a unit modulo $M=2^n-1$. Put
$e_j=(-dj)\bmod M$ and $\lambda=\min_j(w(j)+w(e_j))$ for $1\le j<M$,
where $w$ counts ones.

## Results

* **Propositions 1–2.** In odd degree $n=2k+1$, AB is equivalent to APN together with $\lambda\ge k+1$. Equality alone fails already at $n=9,d=11$. The unit $5/3$ has equality for every odd $n\ge5$ and fails APN at every odd multiple of three from nine on.
* **Proposition 3 and Theorem 4.** Cyclic runs of agreements and disagreements give an exact two-copy carry cost. A Fourier second moment over short masks bounds the number of units with $\lambda\ge k$ by $2^{(5/2-\log_2 3+o(1))n}$. For any fixed $0<\epsilon<1/2$, a mask achieves score at most $(2-\log_2 3+\epsilon)n+O(1)$ outside at most $2^{(1-\epsilon+o(1))n}$ units. This counts a necessary condition for AB.
* **Theorem 5.** The exact valuation of $(1+2^b)/(1+2^a)$ for odd $n$ is $(n+\gcd(n,a,b))/2$ unless $b=\pm a\bmod n$, when it is $n$. The proof constructs the required masks by matching positions in a circulant graph.
* **Theorems 6–7 and Corollary 8.** The polynomial counting minimum masks by weight has explicit formulas for Gold, Kasami, Welch and Niho. Its unordered pair with the reversed polynomial distinguishes the four types for odd $n\ge11$, merging the Gold indices and the Gold case of Kasami. The Kasami index is recovered up to sign. The Welch and Niho proofs include finite graph certificates. Recognition is within the stated list.
* **Theorem 9 and Proposition 10.** The Jacobi recursion uses integer binomials and computes the first Gauss unit by an odd root. A rational relaxation gives the best lower bound for the fourth moment at a prescribed second moment and unsigned residue counts. Four cases with $\lambda=k-2,k-3$ pass this relaxation at one fewer bit and fail at the fourth or fifth normalized bit. An independent full Walsh transform checks all their residues.
* **Proposition 11 and Theorem 12.** Restriction gives four explicit high-weight non-APN units at $n=51,57$ and $2^{n-o(n)}$ exclusions along the stated multiples. The finite checks exclude signed ratios with up to six terms in total and [templates](../../../templates/) satisfying $4(L+\ell)\le n$, up to rotation and inversion. The asymptotic result raises the signed term cutoff to $n/6$.
* **Proposition 13 and Theorem 14.** The parity of a triple count on the minimum masks is necessary for APN when $\lambda=k+1$. For $u=\lfloor n/4\rfloor$, the three powers $13/3$, $3\cdot 2^{k-1}-1$ and $2^{2u+1}-2^{u+1}+1$ have this valuation for every odd $n\ge5$. They violate triple parity at every odd $n\ge9$. The [proof](minimum.tex) and [graph verifier](minimum.py) give the finite recurrences, including the separate quartic orientations and the relation to [Leander and Langevin](https://langevin.univ-tln.fr/recherche/slides/dobbconj.pdf#page=26).

The [upstream Walsh paper](../../../walsh/) gives the starting low-bit test. The results here give no classification of arbitrary APN powers. A small digital score excludes AB in odd degree. Additional information is needed to exclude APN. The finite layers test dimensions already studied in the repository, and the high-weight applications rely on proper subfields.

## Checks

Use Python 3.10 or later with assertions enabled, from this directory.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The verifier uses only the standard library, its local Python module and the distributed CSVs. It reconstructs the Welch and Niho graphs, verifies a nonnegative cost after adding a potential, and proves the rational functions by a degree bound and coefficients through degrees 67 and 161. Direct enumeration through odd degree 15 checks the formulas separately. The verifier also exhausts all units at odd degrees three through nine to check the first failure of the AB converse.

The triple test can also be run separately with `python3 -B minimum.py`. It constructs three more carry graphs and verifies truncations of four product graphs. In the $13/3$ case it compares whole matrices after 4 and 172 two-digit repetitions for each of four targets. The degree-four calculation uses exact integer path counts. The smaller degrees are checked by direct mask enumeration and field arithmetic.

[Mask records](masks.csv) contain one deterministic sample at every dimension from 31 to 257. Each row lists $n,d,j,e_j$, both weights and their sum. The generator takes the first qualifying unit in its specified stream for each dimension. Both the exponent and its inverse have weight between $3n/8$ and $n/2$ and at least $n/6$ runs. The 227 scores are at most $31n/83$, with smaller mask weight at most four. The verifier reproduces the input selection and checks each witness directly. The certificates make no global minimum claim. Even dimensions are arithmetic checks only.

[Layer records](layers.csv) contain the field degree, exponent, primitive binary polynomial as a bit mask, valuation, precision, number of contributing orbits, two optimal slopes with their gaps, and the gap at the fixed score from the upstream paper. [Signed residue counts](histograms.csv) include the zero argument in bin zero. [Subfield lifts](lifts.csv) give both ordinary and signed weights, inverses and run counts. To reproduce these three CSVs in place, run the following command.

```sh
python3 -B verify.py --regenerate-layers
```

The optional C++20 finder uses Boost.Multiprecision headers for integer input and products. It precomputes the one- and two-bit residues in both orientations, splits each four-bit candidate into two pairs, and bounds both possible end carries from the low prefix. Two decimal arguments select a single unit in a dimension from 5 through 257.

```sh
mkdir -p build
g++ -O3 -std=c++20 -Wall -Wextra -Wpedantic search.cpp -o build/search
./build/search > build/masks.csv
cmp masks.csv build/masks.csv
./build/search 17 13035
```

To rebuild the paper, use pdfLaTeX with Latin Modern, microtype, amsthm, booktabs, fancyhdr and titlesec.

```sh
mkdir -p build
for pass in 1 2 3; do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build discrepancy.tex || exit 1
done
cp build/discrepancy.pdf .
```

PDFs rebuilt at another time can have different metadata. The manifest covers the distributed files.
