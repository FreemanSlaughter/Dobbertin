# Dimension 41 certificate checks

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Coverage proof](coverage.tex) · [First verifier](verify41.cpp) · [Direct verifier](final41.cpp) · [Class enumeration](coverage.py)

## Independent verification

The subgroup verifier takes two files, the coordinate table and a stream of 64-bit records. Feed one little-endian word per normalized entry in increasing row and lift order. The checker verifies each coordinate and each nonzero collision by exact arithmetic. It writes one unresolved exponent per zero marker. It accepts an optional half-open row interval. For a stream split into consecutive intervals, concatenate the resulting text files in interval order.

To generate the coordinate file from scratch, run the following commands.

~~~sh
g++ -O3 -std=c++20 -march=native -fopenmp coord.cpp -o coord
./coord > L.bin
sha256sum -c coordinate.sha256
~~~

Build and test the independent checkers with the coordinate file in place.

~~~sh
g++ -O3 -std=c++20 -march=native -fopenmp verify41.cpp -o verify41
g++ -O3 -std=c++20 final41.cpp -o final41
./verify41 --test
python3 -B test_verify.py ./verify41 L.bin
python3 -B test_final.py ./final41
~~~

For example, after generating a binary stream for rows 0 through 1023, run the following command.

~~~sh
OMP_NUM_THREADS=1 ./verify41 L.bin 0 1024 < first.bin > first.txt
~~~

All intervals together must cover the rows from zero up to and including 2,006,236. To check all direct records on the concatenated list, run the following commands with Python assertions enabled.

~~~sh
./final41 unresolved.txt collisions.csv > checked.txt
cmp checked.txt survivors.txt
python3 -B coverage.py checked.txt
~~~

The [direct search](finish41.cpp) needs GCC with C++20, PCLMUL, GFNI, AVX-512F, BW, IFMA, VBMI2 and VPCLMULQDQ. It accepts any list of normalized pending exponents. It retries the ratio probes in a different order for interior rows and uses ordinary inputs from the order-164511353 subgroup on the inverse row and as a fallback. The search checks its own output. The separate verifier uses shift-and-add polynomial arithmetic.

~~~sh
g++ -O3 -std=c++20 -march=native finish41.cpp -o finish41
./finish41 L.bin < unresolved.txt > regenerated.csv
cmp regenerated.csv collisions.csv
~~~

For a separate check of the two endpoint rows, generate them with `python3 -B endpoints.py > edge.txt`. Apply the last two programs to that list. The sole surviving exponent is 2,199,023,255,550.
