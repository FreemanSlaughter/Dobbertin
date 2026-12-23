# All binary APN power exponents in dimension 58

This directory completes the classification in dimension 58 by checking the degree-29 subfield from scratch and then excluding nonstandard lifts. See the accompanying paper for the conjugate-pair argument.

## Reproducing the computation

Run `bash run.sh` in this directory with Python 3.10 or later and GCC with C++20 and OpenMP. The degree-29 certificate replay uses the stored binary file and direct powers. The quadratic-extension test recomputes all the exclusions from scratch. Allow about 3 GiB of RAM and several minutes on recent x86-64 processors supporting carryless multiplication. Results are compared with the supplied logs. The faster `python3 verify.py` checks only the lift survivor list and the explicit residual witnesses.

## Degree 29

Exponents must be units modulo M = 2^29−1. A nonunit has gcd with M at least five and therefore gives too many zero derivative values. We identify powers under binary rotation and inversion. Every nonstandard orbit has one certificate, in increasing order of its least exponent. Each certificate is a 32-bit little-endian integer with high half i and low half j, indexing two different inputs starting at index zero.

Use the binary polynomial field with modulus T^29 + T^2 + 1. Enumerate the first 40,000 nonzero even inputs that are least among their conjugates and the translates of those conjugates by one. Squaring maps each such input through an orbit of length 29. The selected inputs represent disjoint orbits of derivative pairs. A valid certificate gives two inputs whose derivative values are conjugate. Squaring the first input enough times gives a second solution pair for the derivative at the other input.

`check29.cpp` enumerates binary necklaces lexicographically, enforces the unit and inverse conditions, then checks every certificate by ordinary field powers and iterative squaring. It does not use the search hash or the search power tables. The positive cases are identified by the classical families.

To regenerate the base file instead, compile and run the optional search.

    g++ -std=c++20 -O3 -march=native -fopenmp fast.cpp -o fast
    OMP_NUM_THREADS=3 ./fast > regenerated.bin 2> search.log
    cmp regenerated.bin base29.bin

On little-endian systems the output order is independent of thread scheduling. The search tests candidate pairs using a hash invariant under squaring. It verifies the conjugacy relation before recording a witness. Missed matches could leave an incomplete search, which the separate checker rejects by counting and testing the records.

## Degree 58

The lifted exponent d is determined by e modulo 2^29−1 and t modulo N = 2^29+1. We take 0 ≤ t ≤ 2^28 using the output Frobenius of degree 29. Restriction to the field of order four forces t divisible by three. The case t=0 fails because all inputs with x^q=x+1 then give zero derivative. The remaining 89,478,485 t values are tested for each of the 59 possible e classes.

`lift58.cpp` uses the derivative lookup of the paper with odd j from 1 to 255. It stores only trace values indexed by multiples of three. It compresses the subfield derivative image using the following exact construction.

Write a subfield value z in coordinates whose i-th bit is h(z^(2^i)), where h takes the parity of the bits selected by the hexadecimal mask 1c585859. The code checks this binary linear transformation has full rank. Squaring rotates the coordinate word. Because the subfield derivative image is closed under squaring, it suffices to generate one representative of each input orbit under squaring and addition by one. For each output word, store all cyclic rotations whose three lowest bits have integer value 1. Discarding these fixed bits leaves a 26-bit exact table address. To test membership, rotate a query word into that form if possible. A hit is conclusive. A word having no such rotation passes the test without exclusion.

The program writes the remaining rotation representatives to `l29.log`. Three nonstandard cases are marked with question marks. Their direct collisions are in `witnesses.dat`, with columns n, polynomial tail, exponent, x, y. The verifier checks irreducibility of T^n plus the indicated binary polynomial tail and evaluates the original four powers.
