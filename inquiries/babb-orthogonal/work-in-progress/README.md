# Unfinished work on short signed relations and Walsh tests

**Draft, 30 December 2026.** This branch preserves unfinished arguments, search programs and completed computations. It is separate from the five packages submitted in [upstream PR #1](https://github.com/FreemanSlaughter/Dobbertin/pull/1). The general conjecture remains open. The statements in the [working paper](checkpoint.pdf) are provisional. The verifier tests finite data only.

## Where the work stopped

| Topic | What is here | What remains |
| --- | --- | --- |
| [Sparse multiplier tests](sieve/counts.csv) | Two C++ implementations agree on 13 lists for odd degrees 19 through 43. The Python verifier checks all 3,419 recorded pairs and [four exclusions](sieve/exclusions.csv). | Audit the completeness of both traversals, including prefix counts and carry wraparound. No run above 43 finished. The sparse condition alone cannot prove high divisibility or APN. |
| [Three-point tests](drafts/probes.tex) | Nine explicit single-ratio certificates in prime degrees 17 through 47. A draft proposes 366 ratios in general and studies how many assignments survive edits. | Referee the sumset estimates, probability bound and passage from tests to assignments. |
| [Short pairs](drafts/transfer.tex) | A proposed interpolation argument transfers a short relation to another degree. | Check simultaneous approximation and rounding. There is no effective cutoff. |
| [One free shift](drafts/single.tex) | A proposed reduction to a finite list of expressions with one variable shift, using [simultaneous signs](drafts/antipodes.tex) and [unit denominators](drafts/unit.tex). | Check stationary placement, ideal reduction and the use of Gold ratio duality. Even a successful reduction would leave the one-shift families to classify. |
| [Digit packets](drafts/packets.tex) | An alternative route would control multiplicities of binomial factors, followed by a [shorter reduction](drafts/singlepacket.tex). | Check borrowing direction, separation of packets, the finite cone argument and simultaneous specialization. The first route only needs the distinct factors. |
| [Larger valuation gap](drafts/boundedroot.tex) | Two proposed arguments, including an [alternative moment estimate](drafts/optional-moment.tex), allow any fixed positive multiple of the square root in the error term. | Review the dependence of constants and reuse of the stationary argument. The companion establishes only an absolute constant. |
| [Trace-word prototype](trace/traceword.py) | Parity expansion, carry bounds, component masks and independent small-field checks. [Appendix C](drafts/cubic-check.tex) describes the direct cubic calculation. | Construct transition matrices, propagate the spaces of products and implement the decision step. The specialized cubic calculation in PR #1 is separate. |

The paper uses **R** for numbered references to the [correlation paper at `3390aef`](https://github.com/sneurlax/Dobbertin/blob/3390aef3adbfd50e6a8f813028391e6bacbcc0ed/inquiries/babb-orthogonal/terwilliger-sdp/terwilliger.pdf). The one-shift argument cites [Gold ratio duality, Corollary 2](../../../gold-duality/selfdual.tex). The appendices also retain the earlier [perturbation](drafts/perturb.tex) and [projection](drafts/rootangle.tex) approaches.

## Relation to the new upstream work

This draft branches from [`45a3d6f`](https://github.com/FreemanSlaughter/Dobbertin/blob/45a3d6fab41612f31ea78c6e57605e0adebf3457/RESULTS.md), 33 commits after the original base `32ce757`. It adds files only under `inquiries/babb-orthogonal/work-in-progress/`. The [upstream guide](../../../RESULTS.md) at that revision reports full coverage through dimension 42, including a [degree-41 census](../../../dim41/), and every even dimension through 80. The first gaps it lists are 43 and 82. Upstream's [high-divisibility study](../../../divisibility/) covers odd degrees through 39. Its [cubic](../../../cubic/), [quartic](../../../quartic/) and [order-five](../../../fifth/) drafts classify fixed irrational ratios under their stated hypotheses. These results overlap some earlier examples. The filtered list here in degree 43 does **not** settle that dimension.

## Exact checks

Use Python 3.10 or later with assertions enabled. The default checks use only the standard library and the files in this directory.

```sh
set -e
sha256sum -c SHA256SUMS
python3 -B verify.py
python3 -B probes/probes.py --write | cmp - probes/probes.csv
```

The default check recomputes the primitive necklace counts and reconstructs each raw output digest from [counts](sieve/counts.csv) and [survivors](sieve/survivors.csv). It tests units, least rotations, inverse closure and every multiplier orbit of weight at most four on those survivors. The comparison set in Section 1 consists of Gold ratios, Welch, Niho, three additional expressions and their reciprocals. Four entries outside that set have costs 12, 12, 17 and 17. These are upper bounds, with no assertion of minimality.

The two searches test full-length mask orbits, omitting the periodic weight-three orbit when three divides the degree. The Python check also tests that orbit. The primitive column counts binary words of least period $n$ up to rotation. The blocked program reports this count by formula and checks its own number of prefixes separately. The default verification cannot detect omitted passing exponents or independently reproduce the one-sided totals.

The other checks verify nine polynomial certificates, exhaust the 512 directed graphs on three vertices for the component routine, compare indicator supports in 289 small-field examples, check all 18 cubic field inputs and recompute both weighted sums through degree 13. The last column of [moments.csv](trace/moments.csv) counts representatives with nonzero $H(D(v))+h(v)$ in Appendix C. The file [cubic.csv](trace/cubic.csv) is an unchanged input from the [companion at `3390aef`](https://github.com/sneurlax/Dobbertin/blob/3390aef3adbfd50e6a8f813028391e6bacbcc0ed/inquiries/babb-orthogonal/cfsg-cosets/cubic.csv).

## Full replays and interruption points

The optional [replay script](replay.sh) builds the two sieve implementations locally with GCC, C++20, OpenMP and unsigned 128-bit integers. It compares raw outputs byte for byte, then checks both against the CSV records. Degree 19 uses an 11-bit suffix because it is too short for the default split.

```sh
OMP_NUM_THREADS=8 bash replay.sh
python3 -B sieve/sieve.py 19 --jobs 2 | cmp - build/scalar/19.txt
```

The independent Python search accepts the listed prime degrees only. It finished 19 and 31. At interruption it had logged 86.82% of degree 41. The blocked degree-49 search last logged 82%. The degree-45 and degree-47 scalar searches also left no complete output. These percentages are progress reports, with no resumable state. Restart a search from the beginning, for example with `python3 -B sieve/sieve.py 41 --jobs 8` or `OMP_NUM_THREADS=8 build/block 49` after compiling. No interrupted rows enter the tables.

The optional direct cubic replay needs x86 PCLMUL support and approximately 1 GiB of memory at degree 28.

```sh
set -e
mkdir -p build
export TMPDIR="$PWD/build"
g++ -std=c++20 -O3 -Wall -Wextra -mpclmul trace/direct.cpp -o build/direct
python3 -B trace/fields.py > build/fields.txt
build/direct < build/fields.txt > build/moments.txt
python3 -B verify.py --moments build/moments.txt
```

To rebuild the PDF, run

```sh
set -e
mkdir -p build
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build checkpoint.tex
done
cp build/checkpoint.pdf checkpoint.pdf
```

PDF metadata may vary across builds. Check the original manifest before rebuilding.

## Additional exploratory sources

The [secant experiments](experiments/secants/) test coefficient patterns, minors and Hessians. The [weight experiments](experiments/weights/) explore carries, triple parity, cyclic traces and projected ranks. The [cubic searches](experiments/cubic/) explore smaller witness sets. [Alternate state counts](trace/alternate.py) and [small matrix spans](trace/quiver.py) record independent checks. These development programs supply no additional certified results. Some use substantial CPU or memory. The default verifier never runs them.
