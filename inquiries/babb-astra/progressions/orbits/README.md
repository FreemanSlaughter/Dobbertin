# Sixteen derivative collisions in dimension 67

[Witnesses](witnesses.csv) · [Search program](search.cpp) · [Independent verification](../verify.py)

The 16 rows here and the step-six row in [the fixed-difference list](../short/witnesses.csv) settle all 17 entries for dimension 67 in the [input table](../geometry/remaining.csv). Each row uses $K=\mathbb F_2[Z]/(Z^{67}+Z^5+Z^2+Z+1)$. Integers encode polynomials by their bits, with the low bit at degree zero. The modulus tail 39 is decimal and $x,y$ are hexadecimal.

For the given step $t$ let
$$
 F(x)=\prod_{j=0}^3 x^{2^{jt}},\qquad D(x)=F(x+1)+F(x).
$$
A row gives $D(x)=D(y)$ with $x+y\notin\{0,1\}$. The four distinct inputs $x,x+1,y,y+1$ have the same derivative, contradicting APN. The polynomial-basis checker verifies this equality directly. To check the certificates in seconds, run the following from this directory.

~~~sh
python3 -B ../verify.py
~~~

## Finding the rows

The starting observation, also used in the Gemini progression search, is that $D(y^{2^j})=D(y)^{2^j}$. Thus values in a common Frobenius orbit are enough. The following changes let us examine billions of inputs with a bounded table.

1. **Rotating coordinates.** Choose a binary linear functional $L$ and encode a field element $v$ as the vector $U_i=L(v^{2^i})$. Test the matrix on a polynomial basis for full rank. Squaring rotates these coordinates.
2. **Cubic evaluation.** The four factors in $F$ are binary linear maps. The degree-four part cancels in $D$, so computing the outputs at all inputs of bit weight at most three determines the algebraic normal form. Use even polynomial masks $x=2i$ to avoid duplicating each pair. Recursively fix the high bits of $i$ by updating the lower-degree terms. On the last nine bits a subset sum transform gives all 512 values.
3. **An invariant under rotation.** Put $V_i=U_iU_{i-1}$ with cyclic indices. Regard $U,V$ as binary polynomials and compute
   $$
   Z^{n-1}U(Z)V(Z^{-1})\bmod (Z^n+1).
   $$
   Simultaneously rotating both words multiplies the two factors by opposite powers of $Z$. The program folds the low 64 bits of the result into a table key.
4. **Comparison.** Keep eight entries per cache line, each with an input index and a partial key. The default search buffers updates for nearby addresses. The ordered variant visits inputs in sequence and uses different bits to choose the replacement slot. For every key match, reconstruct the old input and check all its conjugates using the original field operations.

Different values can give the same key, and table replacement can lose a genuine match. Only a successful verification counts. Exhausting the input limit has no implication for APN.

See also the [OpenMP generator](parallel.md) for the larger fields. It uses deterministic batches and bounded endpoint storage.

## Optional regeneration

On x86-64 Linux with GCC, AVX2 and PCLMULQDQ, use the commands below in this directory. The largest table uses 8 GiB plus about 256 MiB of buffers. A full run can take an hour or more. The last two numeric arguments are the base-two logarithms of the number of table slots and the input limit.

~~~sh
set -e
mkdir -p build
g++ -O3 -march=native -std=c++20 -Wall -Wextra search.cpp -o build/search
echo n,t,tail,x,y > build/rows.csv
for t in 7 8 9 10 12 14 15 18 19 20 24 25 26 28 29 30
do
    case "$t" in
        7)  build/search 67 "$t" 39 29 34 --ordered ;;
        14) build/search 67 "$t" 39 30 34 --ordered ;;
        *)  build/search 67 "$t" 39 30 34 ;;
    esac >> build/rows.csv
done
cmp build/rows.csv witnesses.csv
~~~
