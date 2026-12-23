# Single runs and extremal ranks

Read Dobbertin-IV.pdf for the statements, proofs and open cases. The report is a research draft, with no claim of priority or external peer review. The extremal rank conjecture and the classification for every run length in every odd prime dimension are open.

## Verification

From this directory run the following with Python 3.10 or newer and assertions enabled. No extra Python packages are needed. The checks took about three minutes on the test machine.

    sha256sum -c SHA256SUMS
    bash check.sh

The audit verifies field and collision certificates, all recorded polynomial cycle types and the primitivity and prime-cycle tests, confirms the domains and cross-checks the stored rank tables. It also compares the outputs of the two nonunit implementations. It does not replay the large C++ rank scans. The stored log is audit.log. Source files in source rebuild the document by running pdflatex apn.tex twice there.

The prime-dimensional range in Theorem 16 is unbounded. The finite tables supply the cases indicated in its proof. In particular the only input needed about even m in the large-dimension part is the collection of 497 polynomial group certificates and the special calculation for d = 205. The extra rank observations at dimensions 29 and 31 are separate numerical experiments.

### Single runs

longruns/witnesses.csv stores n, p, t, x in decimal and y in hexadecimal. An integer is the word of coefficients of a binary polynomial, with bit i giving the coefficient of X^i. The modulus is X^n + p(X). Fields, the index set and the derivative collision relation are checked directly by longruns/verify.py. The first 11,034 rows also appeared in report III. To regenerate the complete list on an x86-64 machine with carryless multiplication and a recent GNU C++ compiler, use the following in longruns.

    g++ -O3 -std=c++20 -march=native find.cpp -o findruns
    ./findruns > fresh.csv
    cmp fresh.csv witnesses.csv

See hard/README.md for the larger, targeted tests. Its golden.csv uses the same columns as hard.csv and takes the ceiling of n times (sqrt(5) - 1)/2. check_golden.py verifies the length by integer square root. Run the following in hard for the additional replay.

    g++ -O3 -std=c++20 -march=native golden.cpp -o golden
    ./golden > repeat.csv
    cmp repeat.csv golden.csv

### Other exponents

* indecomp.py independently checks all possible degree splits for odd m up to 1023. fullgroup.py uses the sums of critical points in the report to detect the alternating group.
* critical.py checks critical.csv. Each row gives m, the number of distinct finite critical values, the number with exactly one critical point above them, the least prime factor of m and the preliminary test result. The script also checks a selection by explicit field enumeration.
* cycles.py checks cycles.csv, covering the 19 cases outside the runs left by the preliminary odd-degree test. even.py checks even.csv, including the excluded block sizes and a prime cycle for each successful even degree. Entries p are bit encodings of monic irreducible polynomials, and a zero in the prime column means that the row only excludes block sizes. Run python3 cycles.py build or python3 even.py build to regenerate the corresponding CSV in a copy of the archive. verify205.py checks the special composition and the cycle type for its outer polynomial.
* bounded/bounded.csv contains n,d,p,x,y as decimal words in the same field convention as the single-run list. bounded/verify.py checks the complete selection independently by field arithmetic and also tests the tiny fields. Inside bounded use the following to regenerate.

      g++ -O3 -std=c++20 -march=native -fopenmp bounded.cpp -o bounded
      ./bounded > replay.csv
      cmp bounded.csv replay.csv

### Rank experiments

See search/README.md for the new nonunit censuses, selected units in dimension 29 and the negative Gold exponents. To reproduce the targeted rank calculations for the exceptions to the preliminary critical-value test, from this directory run the following. Dimension 31 requires roughly 9 GiB of memory.

    g++ -O3 -std=c++20 -march=native -fopenmp search/scan.cpp -o scan
    OMP_NUM_THREADS=3 ./scan < misses.in > repeated.csv
    cmp repeated.csv misses.csv

The earlier full unit tables through dimension 23 and the single-run ranks through dimension 31 are included for completeness. In units the following commands reproduce them.

    g++ -O3 -std=c++20 -march=native spectrum.cpp -o spectrum
    ./spectrum > repeated.csv
    cmp repeated.csv ranks.csv
    g++ -O3 -std=c++20 -march=native -fopenmp fast.cpp -o fast
    OMP_NUM_THREADS=3 ./fast > repeated23.csv
    cmp repeated23.csv ranks23.csv
    g++ -O3 -std=c++20 -march=native runs.cpp -o runs
    ./runs > repeated-runs.csv
    cmp repeated-runs.csv runs.csv

The rank tables give the dimension, least rotation of the exponent, least rotation of its multiplicative inverse when that column is present, and the binary rank. The single-run table instead gives the dimension, run length and rank. The rank audits reconstruct the standard classes up to rotation and inversion.
