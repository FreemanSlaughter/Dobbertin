# Four-term progressions in binary APN powers

[Read the paper](progressions.pdf) · [All 229 cases](coverage.csv) · [18 cases still open](remaining.csv) · [Verify the arithmetic](verify.py)

For $n\ge4$ put $F_t(x)=\prod_{i=0}^3 x^{2^{it}}$ on $\mathbb F_{2^n}$. The positions are read modulo $n$, including repetitions. An output Frobenius preserves APN, so a common shift of the positions makes no difference. Replacing $t$ by $-t$ is one such shift. The tables use the smaller residue up to sign.

**Proposed reduction.** Of the [229 pairs](geometry/remaining.csv) left by [Babb and Gemini's progression draft at ac0276f](https://git.cypherstack.com/math-research/dobbertin/src/commit/ac0276fb160c259711b9bc7a36237ddfef3334c5/inquiries/babb-gemini/quartic-progressions), this work excludes **211**. The remaining 18 have prime dimensions from 89 to 113. Together with the earlier arguments, this gives the classification outside that table. The only APN cases there are $n=5,7$ with $\gcd(n,t)=1$. The table makes no APN claim about the remaining pairs. The general Dobbertin conjecture remains open.

**A separate cutoff.** The [uniform proof](geometry/cutoff.md) excludes every step for every $n>127$ using the [cyclic trace estimate](geometry/flags.md). It gives an argument independent of the 229-pair census. Two small matrices control all lengths via inequalities on words of length five. Minkowski's theorem then covers $n\ge150$. There are just three exceptions to the sufficient lattice test in dimensions 128 through 149, and the exact trace estimate handles all three. This conclusion still uses the earlier dimension and component results.

**Cutoff at 113.** The [follow-up](followup/) and [proof review](../review/vertical-cuts.md) extend the independent argument to every $n>113$ with 23 subfield cases and a vertical cut at $(127,11)$. The calculation reproduces all seven vertical coefficients and checks the [75-pair starting list](followup/input.csv) from revision `e70659b`.

## What counts towards the 211

| Method | Pairs | New in this order |
|---|---:|---:|
| [Cyclic trace with generic lines](geometry/flags.md) · [Certificates](geometry/flags.csv) | 125 | 125 |
| [Newton polytopes for the two lists](newton/) · [Certificates](newton/bounds.csv) | 6 | 6 |
| [Fixed differences](short/) · [Witnesses](short/witnesses.csv) | 11 | 11 |
| [Frobenius orbits](orbits/) · [Witnesses](orbits/witnesses.csv) | 16 | 14 |
| [Vertical cuts](followup/vertical.csv) | 7 | 5 |
| [Gemini orbit witnesses](followup/gemini.csv) | 21 | 21 |
| [Gemini algebraic witnesses](followup/algebra.csv) | 8 | 8 |
| [New direct witnesses](campaign/witnesses.csv) | 15 | 15 |
| [Square coefficient lift](campaign/slices.csv) | 1 | 1 |
| [Joint power lifts](campaign/powers.csv) | 5 | 5 |
| [Fourth-moment parity](parity/) | 3 | 0 |

The 71 pairs with explicit collisions include every input-table pair at $n=67$ and every pair with smaller step through eight. They use no point-counting or component arguments. Each witness gives $x+y\notin\{0,1\}$ and $F_t(x+1)+F_t(x)=F_t(y+1)+F_t(y)$. This supplies four distinct inputs with the same derivative. Two such pairs, $(67,14)$ and $(67,19)$, also pass the cyclic estimate. Another two pass the vertical bound. The two Gemini lists are credited in [the follow-up](followup/). Their entries are independently checked here.

The [parity argument](parity/) uses Slaughter's [Walsh expansion](../../../walsh/walsh.tex) to test the number of unordered derivative collisions modulo two. It confirms $(67,19),(71,9),(79,10)$ independently. Even parity is inconclusive. In particular $(67,25)$ has even parity and an explicit collision.

The [short relation search](followup/relations.csv) minimizes the projective estimate over all allowed lengths for each of the 75 original pairs. No further pair passes. The [weighted-degree test](followup/weighted.py) also misses all 13,445 primitive presentations of the [39 pairs at 451f003](campaign/input.csv). The [clipped polytopes](followup/clip.md), [three-dimensional carry space](parity/quotient.md) and [parallel search](orbits/parallel.md) give three ways to pursue the remaining cases.

The [proof review](../review/geometry.md) addresses generic lines, the lift over the Witt ring, and torus strata. The point-counting proofs are drafts for mathematical review. The main issues to check are the semilinear action on the auxiliary cohomology, the comparison of power sums, and the specialization argument for sparse supports. The arithmetic checks verify the calculations, leaving the geometric arguments to the reader.

## Reproduction

Run from this directory with Python 3.10 or later and assertions enabled. The quick check authenticates the input list against its pinned digest, verifies all field moduli and direct collisions, tests the final inequalities and compares both summary tables byte for byte. The second command checks the short-difference identities. The third checks the uniform matrix inequalities and the polygon test.

~~~sh
python3 -B verify.py
python3 -B campaign/relations.py
python3 -B campaign/lifts.py
python3 -B short/verify.py
python3 -B geometry/uniform.py
python3 -B followup/cutoff.py
python3 -B followup/relations.py
python3 -B followup/weighted.py
python3 -B followup/clip.py --raw
~~~

Recompute the geometric coefficients with the following commands. The first two compare a cyclic transfer calculation with direct polynomial multiplication. The third checks small examples by independent convex hull triangulation. The next two use opposite orders for the linear-programming objective in the volume calculation. They can take several minutes.

~~~sh
python3 -B geometry/flags.py | cmp - geometry/flags.csv
python3 -B geometry/check.py
python3 -B newton/volume.py
python3 -B newton/check.py
python3 -B newton/check.py --reverse
python3 -B followup/vertical.py
~~~

The independent parity calculation requires GCC with 128-bit integers.

~~~sh
mkdir -p build
g++ -O3 -Wall -Wextra -std=c++17 -march=native parity/parity.cpp -o build/parity
python3 -B parity/verify.py ./build/parity
python3 -B parity/quotient.py --six
~~~

To check the original 229-pair reduction separately, run the verifier in the pinned draft. If the commit is available locally, the following commands also compare its list with the copy here.

~~~sh
mkdir -p build/upstream
git -C ../../.. archive ac0276fb160c259711b9bc7a36237ddfef3334c5:inquiries/babb-gemini/quartic-progressions | tar -x -C build/upstream
cmp build/upstream/remaining.csv geometry/remaining.csv
(cd build/upstream && sha256sum -c SHA256SUMS && python3 -B verify.py)
~~~

The witness searches are optional. See [the campaign](campaign/) for the latest run parameters. See [fixed differences](short/) and [Frobenius orbits](orbits/) for their build instructions. To update the combined lists from the evidence files, use the verifier's `--write` option. Rebuild the PDF from the notes, [TeX source](progressions.tex) and tables using Pandoc 3 and TeX Live with pdfLaTeX.

~~~sh
python3 -B paper.py
~~~
