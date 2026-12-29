# Weight four in degrees with large prime factors

The [paper](rough.pdf) extends the list of rational supports in the [prime-degree theorem](../quartic-two-slopes/) to every degree n > 1 whose prime divisors all exceed `2^1024`. Reduction of a weight-four APN support to any subfield of degree greater than one preserves all four positions. A Kasami match in that subfield lifts to the original degree. Thus a least composite counterexample to the predicted classification, if also least among all degrees at least 14, must have a prime divisor at most `2^1024`.

The proof uses the [short relations](../quartic-prime/), [four slopes](../quartic-lines/), [three slopes](../quartic-three-slopes/) and [two slopes](../quartic-two-slopes/) constructions. Averaging a positive kernel over units preserves the coprimality required for the twisted point count. The second approximation corollary treats every modulus, with an enlarged bound on the exceptional relations.

## Reproduction

Run these commands in this directory with Python 3.10 or later and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The standard-library verifier checks the quantitative inequalities, 51,360 normalized Ramanujan sums, 715 unit approximants at composite moduli and 15,368 small examples of reduction and lifting. The general argument is in [rough.tex](rough.tex).

To rebuild the PDF use TeX Live.

~~~sh
mkdir -p build
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build rough.tex >"build/pass$pass.txt" || exit 1
done
cp build/rough.pdf rough.pdf
~~~

Timestamps can change when rebuilding the distributed PDF.
