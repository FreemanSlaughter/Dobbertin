# A two-coefficient test in arbitrary order

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](cross.pdf) · [Source](cross.tex) · [Verification](check.py) · [Counts](counts.txt)

Theorem 1 needs only the two additive sum coefficients joining the critical rows. Choosing powers by shortest distances lets one solve the first equation for a variable. The second equation then gives an irreducible divided difference. This works even at zero sums and with competing shortest returns.

Theorem 2 removes the restriction on the constant term in the [shortest cycle theorem](../cycle/) beyond the required odd parity. It classifies formulas reducing to $1+S$ modulo two in the $S$ basis, $S=2^{u/\ell}$ with $u$ coprime to $\ell$, in every order $\ell\ge5$. Corollary 3 includes fractional linear functions of $S$ with odd constant terms and opposite parities of the two linear coefficients. The binomial consequence holds from order four. The finite-field exclusion still depends on the size of the presentation.

## Checks

Run `python3 check.py` with assertions enabled. This compares formula (1) with direct solution of truncated polynomial equations over the field of 16 elements, using one deterministic pseudorandom assignment of ratios per pair. The ratios satisfy the two designated critical equalities and avoid the others. They are formal inputs to the coefficient identities and need not arise on an image torus. The script takes all connected step patterns in orders three through six in which each residue has its smallest or second-smallest positive length, or is absent. For direct elimination it retains the pairs with reverse weight at most eight in the shortest-distance basis.

All 7,788 directional coefficients agree, including 3,006 with tied paths and 732 vanishing coefficients. The checks cover 1,852 pairs with a vanishing sum. These calculations check the path formula only. The geometric assertions use the proof in the paper.

Build the paper with two runs of `pdflatex cross.tex`.
