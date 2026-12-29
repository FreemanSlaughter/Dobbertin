# Derivative densities from secants

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Draft](density.pdf) · [Source](density.tex) · [Finite checks](histograms.csv)

For a fixed normalized fractional Frobenius formula, the empirical distribution of the numbers of unordered derivative pairs approaches a periodic distribution. Its model counts half the ordered sheets fixed in the shift coset. The paper gives explicit errors and identifies the rank deficit forced by one stable component.

For two positive blocks in the range of [Two moving blocks](../blocks/), the first N−2 normalized moments agree with those of a Poisson law of mean 1/2, where N is the unordered secant degree. In particular the limiting rank coefficient is at most 19/60. The growth hypotheses for the Poisson limit are in the final theorem. No universal rank bound for nonstandard powers is established here.

The two CypherStack drafts cited in the paper motivated the use of the full histogram and of uniform truncation. The earlier [negative exponent calculation](../report-IV/source/negative.tex) already gives 77/240 for −5, above the Poisson value.

## Reproduction

Run these commands from this directory with a C++17 compiler.

```sh
g++ -O3 -std=c++17 -Wall -Wextra check.cpp -o /tmp/dob-hist
/tmp/dob-hist > /tmp/dob-hist.csv
cmp /tmp/dob-hist.csv histograms.csv
sha256sum -c SHA256SUMS
```

The program enumerates every derivative pair in 39 examples in odd dimensions 7 through 23. It certifies each binary polynomial by the full orbit of its indeterminate. It checks the exact deletion count and, for the four examples with a stated degree, the cap on regular multiplicities. The rational example is included for comparison without a nontrivial cap test. In the final column the entry at position t, starting at zero, counts all outputs having t unordered pairs, including the pair containing zero. These data illustrate the limiting results. The algebraic proofs require separate review.

Run `pdflatex density.tex` three times to rebuild the paper.
