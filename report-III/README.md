# Rank defects and Dobbertin’s conjecture

Read Dobbertin-III.pdf first. This third report is self-contained and focuses on the odd-prime rank problem. It is a research draft. It proves subcases and gives reproducible searches. It does not prove the general conjecture. The statements make no claim of priority or external peer review.

## How to verify

Run commands from the indicated directories. Python 3.10 or later with assertions enabled suffices for the certificate checks. No third-party Python modules are needed. Full scans use GCC with C++20, x86-64 carryless multiplication and OpenMP. A recent 64-bit Linux system is recommended.

From the archive root, run the following for the checks that avoid the long rank scans.

    bash check.sh

This verifies the 11,034 witnesses for lengths of a single run, 93,800 witnesses for four overlapping sparse classes, and 400 dense candidates. It also checks rank table coverage, the binary matrix reduction on small fields and the exact Kloosterman formula against small fields and the supplied tables. It tests the signed fraction estimates against the rank data. To check the integrity of all files use the following command.

    sha256sum -c SHA256SUMS

## Recomputing all rank tables

The audit scripts establish coverage and check invariants. Recomputing the actual ranks requires the C++ loops. From rank, run the following. The largest run uses about 2 GiB of memory. Allow several minutes for the complete dimension-23 table and the run census on a recent processor.

    g++ -std=c++20 -march=native -O3 spectrum.cpp -o spectrum
    ./spectrum > repeated.csv
    cmp repeated.csv ranks.csv
    g++ -std=c++20 -march=native -O3 -fopenmp fast.cpp -o fast
    OMP_NUM_THREADS=4 ./fast > repeated23.csv
    cmp repeated23.csv ranks23.csv
    g++ -std=c++20 -march=native -O3 runs.cpp -o runs
    ./runs > repeated-runs.csv
    cmp repeated-runs.csv runs.csv

The spectrum and fast programs enumerate all unit classes in their stated dimensions. The two exponent columns are the least binary rotations for the exponent and its modular inverse. The rank column counts derivative values with odd multiplicity on unordered pairs. The runs program is independent and computes ranks for d = 2^t−1 with 2 ≤ t ≤ (n−1)/2. The adjoint proof and the inverse Gold case account for the remaining lengths through n−1.

* audit.py reconstructs the family list, verifies totient coverage, checks the maximum nonstandard ranks and compares single-run rows. audit23.py is an additional check of the larger file.
* compressed.py computes both the original and compressed matrices from binary partitions for every unit class in dimensions 3, 5, 7 and 11 and compares with direct field evaluation. universal.py contains the full-matrix functions.
* middle.py checks the four rank formulas by direct evaluation through dimension 15 and then checks the rank tables supplied as arguments.
* fraction_bound.py evaluates Theorem 3 by integer arithmetic with no rounding of the square roots to floating point. It also enumerates a range of small fractions. In the bound function the first exponent size is signed. Use it only under the hypotheses of the theorem.

## Larger dimensions

The longruns directory covers the 94 prime dimensions from 7 through 509. Each row of witnesses.csv gives n, the polynomial tail p, t, the first input x in decimal and the second input y in hexadecimal. The modulus is X^n + p(X), using binary coefficient words. The program verify.py checks irreducibility in prime degree and the derivative equality directly. To regenerate the data in that directory use the following commands.

    g++ -std=c++20 -march=native -O3 find.cpp -o findruns
    ./findruns > regenerated.csv
    cmp regenerated.csv witnesses.csv

The sparse and dense directories have separate README files with exact search ranges, file formats and optional regeneration instructions. Their verification programs use direct field arithmetic, independent of the collision-finding hashes. The dense sample tests selected high-scoring candidates and does not exhaust the four dimensions.

## Document

Run pdflatex apn.tex twice in source to rebuild the report. References to scripts in the mathematical text correspond to the directories described above.
