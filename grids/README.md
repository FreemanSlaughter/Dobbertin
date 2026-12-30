# Cyclic grids for fractional Frobenius exponents

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](grids.pdf) · [Source](grids.tex) · [Checks](check.py) · [Field examples](examples.csv)

Fix an order $\ell\ge2$, put $\theta=2^{1/\ell}$ and $S=2^j\theta^h$ with $0<h<\ell$, $\gcd(h,\ell)=1$ and $j\ge0$. Write $e=S^\ell$. Consider
$$
R=1+\frac rq C(S),\qquad U=2^{v_2(r)}.
$$
Here $r\ne0$ is even, $q$ is positive and odd, $\gcd(r,q)=1$, and $C$ is a primitive integral polynomial of degree below $\ell$ with odd constant and linear coefficients.

Two sufficient tests give a shift-stable regular collision component for the ratio and its inverse.

* **Theorem 1.** With $d=\gcd(e-1,C(1))$, test $\gcd(U-1,d/\gcd(d,q))>1$. The proof uses doubly transitive actions on successive ratios of labels. Corollary 2 gives a positive lower proportion of presentations in every fixed order.
* **Theorem 4.** Suppose $eU^\ell>(U+1)^\ell$. A sufficient condition is a prime $p\mid U-1$ prime to $q$ and a root $\lambda$ of $X^\ell-2$ in $\mathbb F_p$ such that $2^j\lambda^h\ne1$ is a root of $C$ there. The proof uses independent cyclic rotations. The theorem gives a more general condition on a tuple.

In order three the second test applies to $S=\theta$ when $v_2(r)$ is positive and even, $3\nmid q$ and $3\mid C(-1)$. The paper gives the resulting field-size threshold and treats the common kernel by using the image torus of the parametrization. The proof of both tests uses the unique local branch in Lemma 3. Other branches elsewhere on the cover can be present. This is a research draft. A general classification in order three remains open.

## Reproduction

Run the following commands in this directory with Python assertions enabled.

```sh
python3 -B check.py | cmp - examples.csv
pdflatex grids.tex
pdflatex grids.tex
pdflatex grids.tex
```

The script checks the scaling identities and the signs of the resulting exponents in 1,418 arrays for orders 2 through 12. It generates 39 finite-field collisions for 12 formulas in orders 2 through 7. The first nine columns specify the test and the formula, with $C(Z)=c_0+c_1 Z+c_2 Z^2$. The remaining columns specify the dimension, the binary polynomial modulus including its leading bit, the specialized exponent and two arguments. All field elements use the polynomial basis with the constant coefficient in the low bit. The four distinct inputs are $x,x+1,y,y+1$. Their powers sum to zero and their slopes are not all equal. The script checks field irreducibility, skips inadmissible degrees and records only found examples. These checks illustrate the formulas. They do not verify the geometric proofs.
