# Nine-pair fibers in odd and prime degrees

**Draft.** [Working note](prime.pdf) · [Source](prime.tex) · [Independent checker](verify.py)

The candidate first odd and prime degrees are 35 and 37, respectively, for
`d = 2^n − 2 − 2^t` with `3t ≡ 1 mod n`. The proposed argument uses the
upper bound and small-degree counts of the
[negative-block paper](https://github.com/sneurlax/Dobbertin/tree/58f789e0dadae38ac347c80126b31afd5d0dbaa0/inquiries/babb-gemini/negative-density).
The earlier paper supplied the two rows copied into [odd.csv](odd.csv).
The new data in [histogram.csv](histogram.csv) give maximum seven in
degrees 29 and 31. Coordinates are decimal polynomial-basis integers,
with modulus encoded by `(1 << n) + tail`.

The C++ program enumerates translation pairs using squaring and the
Euclidean algorithm. The Python checker instead enumerates multiplicative
orbits of nonzero trace-zero elements and counts outputs in cyclic
coordinates. It also checks both nine-pair examples directly. The orbit
enumeration, the normalization of the histogram and the imported bounds
still need a proof audit before the proposed conclusion can be submitted.

## Reproduce

Use Python 3.10 or later with assertions enabled. The larger count takes
several minutes. Allow at least 2 GiB free memory for the generator.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra generate.cpp -o build/generate
build/generate > build/histogram.csv
cmp histogram.csv build/histogram.csv
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build prime.tex
done
cmp prime.pdf build/prime.pdf
```

PDF comparison assumes matching TeX and font versions.
