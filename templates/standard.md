# Exact standard-family test

`standard.py` decides whether a fixed template belongs to the six standard APN families, up to an output Frobenius power and modular inversion, for every sufficiently large prime dimension. It can also decide membership in a specified dimension, including even and composite dimensions. A **nonstandard** result leaves the APN question open for that exponent.

The program uses Python 3.8 or later and only the standard library. Run the built-in checks with assertions enabled.

```sh
python3 standard.py --self-test
```

## Input and examples

Give the positive integer `ell`, followed by two JSON lists of integer coefficients in **ascending** order of powers. Both lists must have odd constant terms. For example, `[1,1,-1]` means $1+X-X^2$. Quote the lists in a shell.

```sh
python3 standard.py 4 '[1,1,-1]' '[1]'
python3 standard.py 3 '[1,0,1]' '[1]' --n 1700 --n 1703 --check
python3 standard.py 1 '[1]' '[3]' --n 500 --n 501
python3 standard.py 1 '[11]' '[1]' --n 7 --n 701 --show-d
```

| Template | Expected result |
| --- | --- |
| $1+2^{1/4}-\sqrt 2$ | Niho, $j=1$ |
| $1+2^{2/3}$ | Gold, $j=2$. Nonstandard at $1700$ and standard at $1703$ |
| $1/3$ | Reciprocal Gold and Kasami. Undefined at $500$ and standard at $501$ |
| $11$ | No number-field match. A Welch match at $7$ and no match at $701$ |

Each `--n` requires $n\ge2$ and $\gcd(n,\ell)=1$. The flag `--check` repeats the large-degree decision by direct orbit search. Use it for moderate $n$, since the scan can examine order $n$ representatives with $n$ bits each. The flag `--show-d` adds the positive exponent in hexadecimal, using $2^n-1$ for a zero residue.

## Reading the JSON

* `eventually_standard_at_primes` records the exact number-field decision. The list `matches` identifies every matching family and which of $P/Q$ or $Q/P$ equals its entry. Equal reciprocal entries are reported once.
* `j` is the order of $P(\theta)-Q(\theta)$ at $\theta$, where $\theta=2^{1/\ell}$. If the two values agree, the exponent is linear in every defined degree, `j` is `null`, and the list is empty.
* `s` is the larger input degree after discarding trailing zeros. `H` is the larger sum of absolute coefficients.
* Each requested dimension gets a status of `standard`, `nonstandard`, or `undefined`. The last means the input denominator has no modular inverse. The output gives its gcd with $2^n-1$ in hexadecimal. The program tests the original denominator even if $P,Q$ have a common factor.
* A standard result includes one witness. Its `target` is either $d$ or its modular inverse. For the reported family representative $S$, the witness satisfies $\mathrm{target}\equiv 2^{\mathrm{shift}} S\pmod{2^n-1}$. The field `k` is present for Gold and Kasami. The program verifies this congruence before returning a witness.

## Arithmetic and bounds

The number-field stage implements the fixed-template theorem in [standards.tex](standards.tex). Reduce polynomials by $X^\ell=2$, using integer coefficients only. If the reduced difference is nonzero, write it as $\sum c_r X^r$ and compute

$$
j=\min_{c_r\ne 0}(r+\ell v_2(c_r)).
$$

For each candidate $S$, compare $P=QS$ and $Q=PS$ in the reduced power basis. The candidates and their finite representatives are as follows. Put $n=2t+1$ for the three odd-degree rows and $h=t/2$ for even $t$, $h=(3t+1)/2$ for odd $t$.

| Family | Number-field entry | Finite representative $S$ | Finite condition |
| --- | --- | --- | --- |
| Gold | $1+\theta^j$ | $2^k+1$ | $\gcd(k,n)=1$ |
| Kasami | $1-\theta^j+\theta^{2j}$ | $2^{2k}-2^k+1$ | $\gcd(k,n)=1$ |
| Welch | $1+3\sqrt2$ for $2\mid\ell$ | $2^t+3$ | odd $n$ |
| Niho | $1+2^{1/4}-\sqrt2$ for $4\mid\ell$ | $2^t+2^h-1$ | odd $n$ |
| Inverse | $-1$ | $-1$ | odd $n$ |
| Dobbertin | none | $-1+\sum_{i=1}^4 2^{im}$ | $n=5m$ |

For a specified degree, compute $e=\ell^{-1}\bmod n$ and evaluate $d=P(2^e)/Q(2^e)$ modulo $2^n-1$. The [composite-dimension proposition](compositestandard.tex) applies when

$$
n>96(s+\ell\log_2 H)+336\ell.
$$

The strict comparison uses $2^{n-96s-336\ell}>H^{96\ell}$ with integer bit lengths. At these degrees Gold and Kasami use $k=je\bmod n$ and require $\gcd(j,n)=1$. Welch and Niho specialize with shift $(n+1)/2$. The inverse family requires odd $n$. A Dobbertin match is excluded by the bound.

At all smaller admissible degrees, the program directly searches the six finite families. Multiplication by two rotates the $n$ binary digits of a residue. A cyclic string search therefore tests all shifts, also checking the reciprocal target when it exists. Gold and Kasami need only $1\le k\le n/2$, since replacing $k$ by $n-k$ multiplies the corresponding representative by $2^{-k}$ or $2^{-2k}$ respectively.

The self-tests cover both orientations, even dimensions, nonunit denominators, the strict bound, accidental matches, and the two Niho cases. They compare the direct search with an explicit orbit enumeration for every residue in dimensions 2 through 10.
