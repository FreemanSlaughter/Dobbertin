# The closing polynomial for two terms

The starting point was the unfinished Mythos experiment on $a+2^e$, where $\ell e\equiv j\pmod n$. In the notes here $a$ is an odd integer, $j$ a signed twist, and $\ell\ge2$ the number of rows. A reduced twist means $\gcd(j,\ell)=1$. The method eliminates all but one variable from a pair of derivative lists. A geometric factor is taken over the rational parameter field after extending the constant field to $\overline{\mathbb F}_2$. The number of roots after specialization to one small field can be quite different.

## Findings for review

* [One positive block](chain.md) gives the proposed general irreducibility result for $a\ge3$ and every nonzero twist, using Slaughter's monodromy drafts. Among reduced twists only Welch splits. There is no condition on $\gcd(a,2^{|j|}-1)$. For two rows there is an additional unreduced exception with $a=2^k+1$ and $j=2k$.
* [The Welch cubic](welch.md) gives its two explicit factors and shows that the one-step shift exchanges the components. The [single-run endpoint](single-runs.md) gives the inverse Gold exception and an irreducibility argument for the other reduced twists at $a=-1$. The earlier half-Frobenius note on CypherStack branch `babb-gemini/inquiries` at `21b61fc` also treats the Welch components.
* [Finite certificates and the complete census](survey.md) give a separate specialization proof over a bounded range of coefficients. There are 1,819 checked specializations in 602 groups. A two-link return extends the proof to arbitrarily long chains. In particular it gives geometric integrality of the smooth open for both signs of the twist when $a=-m$, $3\le m\le31$ odd, and the twist is reduced.
* [Direct derivative spectra](spectra.md) cover 2,992 parameter triples for $3\le n\le19$, $-15\le a\le15$ odd and every bit position. Of 2,167 distinct dimension and exponent pairs, 298 are APN and all match standard families. The note derives the correction to the raw second moment needed to count regular points.
* [The exact halfway position](half.md) treats $m+2^h$ in degree $2h$. It supplies the two-row zero-offset argument in the [uniform classification draft](../moving-bit/all-degrees.pdf).

## What happened at 9 and 3

At $(a,j,\ell)=(9,3,2)$ the seeded sample gave 427 roots in 240 trials over $\mathbb F_{4096}$. Its high mean persists in a complete count. The full-degree squarefree cases have **26,023,200 roots in 16,627,168 polynomials**, a mean of 1.5651. The [group calculation](chain.md) gives geometric group $\mathrm{PGL}_2(8)$ and limiting mean one. Here 788,864 of the full-degree squarefree polynomials split completely. Their frequency of about 4.74% is much larger than the limiting $1/504$. A separate count matching both derivative rows certifies the total including degree drops and repeated roots.

The actual exponent at $n=9$ in the [direct field experiment](spectra.md) is 73, the norm to $\mathbb F_8$. This is a different finite-field phenomenon. The degree of the parameter field in the polynomial survey need not be an admissible dimension for the fractional twist.

## Reproduction

Use Python 3.10 or newer with assertions enabled from this directory.

~~~sh
python3 -B check_welch.py
python3 -B check_half.py
python3 -B certificates.py
python3 -B census.py
python3 -B spectra.py
~~~

The two CSV files have different meanings. [witnesses.csv](witnesses.csv) contains specializations and factor degrees. [spectra.csv](spectra.csv) contains complete derivative histograms. The [eleven paper](../moving-bit/eleven.pdf) uses its own separate table of direct collisions and a smaller standalone polynomial certificate.
