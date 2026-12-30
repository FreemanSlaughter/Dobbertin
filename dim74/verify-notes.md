## Four exceptional restrictions

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The [subgroup argument](exceptions.tex) covers the Welch and Niho restrictions to degree 37 and their inverses. The four columns of [exceptions.csv](exceptions.csv) are the exponent `e` modulo 2^37 − 1, residue `t` modulo 5331 up to sign, probe index `j` and subfield witness `x`, all decimal. The field polynomial has binary tail 63 with the constant bit first. The trace of the order-5331 generator is 107534244134.

Run `python3 -B check_exceptions.py` with assertions enabled to verify all 3,552 original equalities. The check uses binary polynomial arithmetic and needs no compiled solver.

To regenerate the witnesses on Linux x86-64 with GCC and PCLMUL, run the following from this directory.

~~~sh
work=$(mktemp -d)
g++ -std=c++20 -O3 -mpclmul exceptions.cpp -o "$work/exceptions"
"$work/exceptions" > "$work/exceptions.csv"
cmp exceptions.csv "$work/exceptions.csv"
~~~
