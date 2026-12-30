# Research in progress

This draft contains four unfinished investigations. It is based directly
on [upstream main at 45a3d6f](https://github.com/FreemanSlaughter/Dobbertin/commit/45a3d6fab41612f31ea78c6e57605e0adebf3457).
The [review submission](https://github.com/FreemanSlaughter/Dobbertin/pull/2)
contains the earlier papers and complete packages. This branch adds
only the checkpoints below and a local build ignore file.

| Work | Saved evidence | What remains |
| --- | --- | --- |
| [Nine-pair fibers](negative-prime/) · [Draft PDF](negative-prime/prime.pdf) | Histograms in degrees 29 and 31 and nine-pair examples in 35 and 37 | Audit the orbit counting, normalization and earlier bounds before asserting the first odd and prime occurrences. |
| [Four-term progressions](quartic-progressions-extra/) | 57 direct collisions and five pivot schedules | The interrupted runs at (89,24) and (109,25) supplied no checked hit. The [comparison](quartic-progressions-extra/comparison.csv) marks 15 pairs pending, conditional on the submitted proofs. |
| [Prime-degree sweep](quartic-residual/) | 2,948,643 signed cases from primes 997 through 1193, including a [complete restart list](quartic-residual/pending.csv.gz) | Resolve the 49,595 remaining inputs, verify any new basis certificates, and audit the geometric hypotheses. |
| [Smaller projection limits](quartic-tilted/) | Two interval covers for a proposed table at 1,600,000 and 1,700,000 | Justify the lifting thresholds, including the signed offsets at index 19. The review submission retains the bound 6,400,000. |

Of the 17 pairs in the [companion progression submission](https://github.com/FreemanSlaughter/Dobbertin/pull/3),
(97,13) occurs among the direct witnesses here. The projective torus
estimate in the review submission addresses (89,12). The comparison
applies those two tests to the pinned list and makes no assertion of
APN for any unclassified case.

## Check the snapshot

Run from `inquiries/babb-gemini/` with Python 3.10 or later. The checks
use only the standard library and require assertions. The census and
prime-degree sweep may take several minutes. See each directory for
optional search commands and computational requirements.

```sh
set -eu
for d in negative-prime quartic-progressions-extra quartic-residual quartic-tilted
do
  (cd "$d" && sha256sum -c SHA256SUMS && python3 -B verify.py)
done
```

A successful run checks the saved data within the scope of each verifier.
The first-occurrence claim, the lower projection thresholds and the
classification for the unresolved prime degrees remain open in this draft.
