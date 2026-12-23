# Exact rank searches

The C++20 scan reads two integers per line, the degree and exponent. Its CSV stores one rank per exponent. The canonical input and output orbit rules are described in the report. The program uses OpenMP and can use carryless multiplication on platforms supporting it. The alternate nonunit implementation uses scalar polynomial arithmetic and multiplicative subgroup cosets.

## Check the stored data

Run in this directory with Python 3.10 or later. The audit reconstructs the tested classes, checks the list of full ranks against standard exponents, compares all 28 run ranks with the third report and its proved symmetries, and summarizes the data. Recomputing individual ranks requires the C++ scan.

~~~sh
python3 audit.py
~~~

## Recompute

~~~sh
g++ -std=c++20 -O3 -march=native -fopenmp scan.cpp -o scan
g++ -std=c++20 -O3 -march=native quotient.cpp -o quotient
export OMP_NUM_THREADS=2
python3 audit.py nonunits | ./scan >replayed.csv
cmp replayed.csv nonunits.csv
./quotient >alternate.csv
cmp alternate.csv nonunits.csv
python3 candidates.py 29 | ./scan >replayed29.csv
cmp replayed29.csv units29.csv
~~~

On the test machine the degree-29 run needed about 13 minutes on two CPU cores and a little over 2 GiB RAM. To reproduce just the two largest recorded nonstandard ranks outside run classes, use the following smaller selection.

~~~sh
printf '29 32771\n29 53687091\n' | ./scan
~~~

The header field.hpp comes from the third report. Only the nonunits at dimensions 11 and 23 are exhaustive over all nonunits. The degree-29 search is exhaustive within the stated union of unit classes.

## Exceptional finite degrees for three negative Gold exponents

The program negative.cpp adapts the third report's independent necklace enumerator. It computes exact ranks of the exponents minus 5, minus 9, and minus 17 in the remaining dimensions of the corollary. To reproduce the table run

~~~sh
g++ -std=c++20 -O3 -march=native negative.cpp -o negative
./negative >replayed-negative.csv
cmp replayed-negative.csv negative.csv
~~~
