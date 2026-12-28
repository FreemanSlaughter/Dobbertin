# Weight-three APN powers in every dimension

[Research draft](classification.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

For n ≥ 3 the classification covers all powers with three distinct binary positions. There are no such APN powers in even dimensions or at n = 3. In odd dimensions n ≥ 5 the only ones are rotations of 13 and 2^((n−1)/2) + 3. These are the Kasami and Welch cases. The result also applies by inversion to invertible exponents whose inverse has three positions. The general Dobbertin conjecture remains open.

The paper includes the [prime-dimensional proof](../weight-three/) and extends it using a height coordinate and a finite cyclic coordinate for noninvertible multipliers. For a multiplier ℓ and t = gcd(n,ℓ) the relative error in the fixed point estimate is bounded by (B − 1) 2^(−n/(2t)), where B is a Betti number bound. Theorem 5 gives two size tests. The induction on subfields is Lemma 8.

## Verification

Use Python 3.10 or later with assertions enabled. The fast verifiers use a C++20 compiler on x86-64 with PCLMULQDQ. Run these commands in Bash from this directory.

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
out=$(mktemp -d)

# Base case through dimension 256 and prime powers
(cd ../report-II/cubic && python3 -B verify.py)
python3 -B primepowers.py check pp.csv

# Rebuild the lists left by the two interval arguments
g++ -O3 -std=c++17 semiprime_bound.cpp -o "$out/semiprime"
"$out/semiprime" "$out/pq.csv" > "$out/pq.log"
cmp "$out/pq.csv" semiprime_gaps.csv
cmp "$out/pq.log" semiprime_bound.log
python3 nine_prime.py "$out/nine.csv" > "$out/nine.log"
cmp "$out/nine.csv" nine_prime_gaps.csv
cmp "$out/nine.log" nine_prime.log

# Rows with two repeated pairs in semiprime_gaps.csv
g++ -O2 -march=native -std=c++20 tensor_eval.cpp -o "$out/tensor"
"$out/tensor" < tensor.csv > "$out/components.csv"
python3 tensor_check.py semiprime_gaps.csv "$out/components.csv" | tee "$out/tensor.log"
cmp "$out/tensor.log" tensor.log

# All other mixed dimensions
python3 coverage.py
g++ -O3 -std=c++20 -mpclmul verify.cpp -o "$out/verify"
gzip -dc small.csv.gz medium.csv.gz large.csv.gz | "$out/verify"
```

| Part | Records | Check |
| --- | ---: | --- |
| Prime powers beyond the base and analytic tests | 3,942 | Period arithmetic, largest n = 19,683 |
| Two repeated pairs at pq | 79,609 | 79,608 tensor obstructions and one direct collision |
| Remaining pq | 57,129 | Direct derivative collisions |
| Nine times a prime | 24,790 | Direct derivative collisions |

The last two rows together give 81,919 collisions, 217 field polynomials and largest dimension 13,129. The three compressed files split them by the second field degree q at 256 and 500. Their row format is in Section 7.4. For the prime case follow the [203,642-collision verification](../weight-three/README.md). The prime case and the computation through 256 have overlapping dimensions. The analytic inputs include [Moore triples](../moore-triples/), [Report II](../report-II/), and [Report III](../report-III/).

## Optional regeneration and typesetting

[Prime-power search instructions](primepowers.md) describe the period encoding. The mixed-degree search is independent of its verifier. It uses a semilinear recurrence of block size at most three. Running it from scratch takes longer than checking the stored answers.

```sh
g++ -std=c++20 -O3 -march=native search.cpp -o "$out/search"
python3 coverage.py jobs | "$out/search" > "$out/regenerated.csv"
gzip -dc small.csv.gz medium.csv.gz large.csv.gz | cmp - "$out/regenerated.csv"
```

Run `pdflatex classification.tex` three times from this directory in a checkout containing the adjacent `weight-three` directory. The two proof fragments there are shared to keep the monodromy argument identical in both papers.
