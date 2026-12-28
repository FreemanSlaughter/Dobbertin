# Weight-three APN powers in prime dimension

[Research draft](weight.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

For prime n at least 7 the only APN powers of binary weight three in this draft are rotations of 13 and 2^((n−1)/2) + 3. These are Kasami and Welch powers. The paper also discusses dimensions 3 and 5. It leaves unrestricted binary weights and odd composite degrees open.

The proof uses the [homogeneous monodromy theorem and fixed point bound](../moore-triples/), [progression classification](../report-II/) and [Report III, Theorem 3](../report-III/).

## Verify the finite part

Run with Python 3.10 or later and a C++17 compiler. Keep assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 coverage.py > /tmp/weight-limits
g++ -std=c++17 -O3 list.cpp -o /tmp/weight-list
/tmp/weight-list < /tmp/weight-limits > /tmp/weight-jobs
python3 verify.py /tmp/weight-jobs certificates.csv
```

Expect `All 203642 derivative collisions verified. Largest prime 769`. The first two programs enumerate all cases outside the analytic arguments. The last checks coverage, field moduli and derivative collisions independently of the search algorithm. Each row gives n, modulus tail, b, c, x, y. Only y is hexadecimal.

Optional regeneration uses x86-64 with PCLMUL and C++20.

```sh
g++ -O3 -march=native -std=c++20 find.cpp -o /tmp/weight-find
/tmp/weight-find < /tmp/weight-jobs > /tmp/weight-fresh.csv
cmp /tmp/weight-fresh.csv certificates.csv
```

Run `pdflatex weight.tex` three times with `polar.tex` and `negative.tex` alongside it to rebuild the PDF.
