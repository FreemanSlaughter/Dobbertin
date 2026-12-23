# Partial results on Dobbertin’s conjecture, second report

Start with Dobbertin-II.pdf. This archive includes the earlier report's results and their supporting files. The draft gives several proofs for subcases. It leaves the overall conjecture open. The proofs have not had external peer review, and we make no claim to priority.

The computations work offline. Use Python 3.10 or later with assertions enabled. No third-party Python packages are required. The large searches also use GCC, C++20 and OpenMP. The binary certificate for degree 29 uses little-endian byte order. The scripts are intended for a 64-bit Linux system. Run commands in the directory indicated. All positive classifications use the classical APN family theorems referenced in the paper.

## All exponents in even dimensions 44 through 60

The nine dimensions have 19, 21, 15, 20, 23, 17, 23, 27 and 16 surviving Frobenius orbits respectively. The only families represented are Gold, Kasami and Dobbertin. Section 16 explains the reductions.

* From `all`, run `bash run.sh` for the eight dimensions other than 58. This includes the smaller fields used by these computations.
* From `degree58`, run `bash run.sh` to verify the 9,203,878 smaller-field collision certificates and repeat the full lift computation for 58.
* For a faster but partial audit, run `python3 verify.py` in each directory and `python3 crosscheck.py` in `all`. These check the surviving classes, explicit residual witnesses and a small test of the lifting code. They do not rerun the large exclusions. Read each directory's README for implementation details, approximate memory and hardware needs, and the log formats.

Both full scripts build into new temporary directories and compare the results with the supplied logs. They can take appreciable time. Run them sequentially to limit memory use.

## Structural results in quadratic extensions

Run the following commands in `gold`. The finite computation for indices 2 through 14 should match `results.log`. The proof for indices at least 15 uses only the eight-vertex computation in `tournaments.py`. The inverse cube reduction uses `invcube_check.py` for the short interval checks and the dimension-ten computation.

```sh
g++ -std=c++17 -O3 gold_bound.cpp -o gold_bound
./gold_bound
python3 check_witnesses.py
python3 check_cubic.py
python3 crosscheck.py
python3 tournaments.py
python3 invcube_check.py
```

Here `check_witnesses.py` evaluates 13 explicit exceptional collisions, `check_cubic.py` checks the cube trace table, and `crosscheck.py` independently checks a small range of Gold masks. The proof of the additive quotient theorem in Section 15 uses no computation.

## Bounded weight and quotients

* From `cubic`, run `python3 verify.py`. This enumerates all weight-three rotation orbits in dimensions 7 through 256, applies the indicated theoretical exclusions, and checks 571,321 direct collisions. Its README documents the binary format. The three verification logs partition this range.
* From `quartic`, run `python3 verify.py`. This checks 29,974 collisions and the remaining eight Kasami orbits in dimensions 35 through 44, 46 and 48.
* From `ratio`, run `python3 check.py`. It verifies 6,609 four-point certificates for the finite part of Theorem 12. Each decimal row gives the dimension, step, field polynomial tail and four graph parameters. The large-dimension proof uses signed binary coefficients.
* From `quotients`, run `python3 verify.py`. It enumerates the required pairs of different quadratic exponents for dimensions 7 through 155 and checks 50,017 odd-dimensional and 14,244 even-dimensional four-point witnesses. The verifier needs no C++ solver. Each row gives decimal n, i, j, p followed by four hexadecimal graph parameters. The field polynomial is X^n + p(X) with bit k the coefficient of X^k. The optional solver can regenerate the data on x86-64 with carryless multiplication.

```sh
g++ -std=c++20 -O3 -march=native scan.cpp -o scan
./scan 155 1 < fields.dat > odd-regenerated.csv
./scan 155 0 < fields.dat > even-regenerated.csv
cmp pairs.csv odd-regenerated.csv
cmp even.csv even-regenerated.csv
```

## Independent moment checks

From the archive root, run `python3 universal.py` to check the binary moment and rank identities of Section 17 directly in dimensions two through eight, including nonunit exponents, and the failed parity shortcut in dimension 11. Run `python3 folded.py` for the shorter subfield moment identities in dimensions four, six, eight and ten. These are illustrative checks of the proofs.

The older progression tests for dimensions 257 and 509 give an independent route to those two instances of the general equally spaced result. Each row of `progressions.csv` gives n, a and a coefficient k of odd parity. From the archive root, run the following programs.

* `python3 audit.py` uses a geometric sum for the inverse and cyclically rotates each coefficient index.
* `python3 check_progressions.py` evaluates the formula in Section 5 directly.
* `python3 test_small.py` compares the criterion to actual derivative tables in dimensions 5, 7, 9 and 11. Through dimension 9 it checks every coefficient individually.

To regenerate the coefficient file use `python3 generate.py > regenerated.csv`. This chooses candidate indices with a deterministic seed. The checkers depend only on the recorded coefficients. For a single instance try `python3 progression.py 257 77`. The optional third argument limits the coefficient search and defaults to 64. A single odd coefficient proves exclusion. An unsuccessful partial search is inconclusive.

## Document and file integrity

The LaTeX sources are in `source`. Run `pdflatex apn.tex` twice there. To check the distributed files from the archive root on Linux, use `sha256sum -c SHA256SUMS`.
