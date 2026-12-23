# Partial results on Dobbertin’s conjecture

The accompanying PDF is a research draft. It does not settle the full conjecture. The certificates use binary polynomial coordinates, and the checkers work offline. Use Python 3.10 or newer without the -O flag. Only the finite Gold threshold calculation needs a C++17 compiler. The large search generators are optional.

## Verification

Run each command from the indicated directory.

* From cubic, run `python3 verify.py`. It reconstructs the rotation orbits in dimensions 7 through 256, applies the indicated theoretical exclusions and checks 571,321 explicit collisions. The README describes the binary format. The three verification logs partition this range.
* From quartic, run `python3 verify.py`. It checks 29,974 collisions and the remaining eight Kasami orbits. Both this and the cubic check rely on the classical APN theorems for the positive cases.
* From gold, run the commands below. The C++ program should exit successfully with the output in results.log. It checks the whole finite range in the reduction, including dimensions that need not be coprime to the Gold index. The Python programs check the 13 exceptional collisions, the cube trace table, and a small independent cross-check of the Gold masks.

```sh
g++ -std=c++17 -O3 gold_bound.cpp -o gold_bound
./gold_bound
python3 check_witnesses.py
python3 check_cubic.py
python3 crosscheck.py
```

* From the archive root, `python3 progression.py 257 77` tests the progression of step 77 modulo 257. A single odd coefficient proves exclusion. The optional third argument limits the coefficient search and defaults to 64. If only a subset of coefficients has been tested, absence of an odd coefficient is inconclusive.

## Paper

The source directory contains the LaTeX files. Run `pdflatex apn.tex` twice there. The proofs for the norm sequence and common divisors of cubic offsets do not rely on numerical checks. The cube lift proof only needs tiny tables. The higher Gold lift result uses both the dimension reduction and the supplied calculation.

## Equally spaced bits in dimensions 257 and 509

Each row of progressions.csv contains n, a and a coefficient k of odd parity. For each dimension these cover all steps through (n−1)/2, with reversed steps accounted for by rotation. From the archive root run either checker with assertions enabled.

* `python3 audit.py` uses a geometric sum for the inverse and cyclically rotates each coefficient index.
* `python3 check_progressions.py` evaluates the formula in Section 5 directly.
* `python3 test_small.py` compares the criterion to actual derivative tables in dimensions 5, 7, 9 and 11. Through dimension 9 it checks every coefficient individually.

To regenerate the coefficient file from the archive root use `python3 generate.py > regenerated.csv`. This chooses candidate indices using a deterministic seed. The checkers only use the recorded coefficients, independently of how they were found.
