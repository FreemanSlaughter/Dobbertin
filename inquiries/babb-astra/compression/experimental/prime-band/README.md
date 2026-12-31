# Fourth-moment experiments in small prime degrees

This package records an independent finite-band calculation and a fixed
70-point experiment. All supplied proof checks use the Python standard
library and exact integer arithmetic. The search that selected radii and
phase weights used floating-point optimization. Its candidates enter the
results only after strict integer comparisons.

Babb and Gemini's later [prime-sharpening result](https://git.cypherstack.com/math-research/dobbertin/src/commit/58f789e0dadae38ac347c80126b31afd5d0dbaa0/inquiries/babb-gemini/quartic-prime-sharpening/README.md)
at commit `58f789e0dadae38ac347c80126b31afd5d0dbaa0` classifies every
prime degree above 1439. The package here documents another method and
checks part of that range independently. It supplies no improved global
prime cutoff. Its geometric conclusions use the component and trace
inputs specified in [the method note](method.md).

## Verified stopping point

* In the [70 fixed inputs](input1400.csv), 65 have strict fourth-moment
  certificates and [five remain](remaining1400.csv) under this method.
  This input list came from an exploratory scalar scan. It is not a
  complete census of every support in degrees 1400 through 1470.
* The independent cover for prime degrees from 1447 through 1459 visits
  11,858,377 dyadic cubes and checks 79,065 exact prime-grid points.
  It leaves 1,721 signed supports. The [scalar comparisons](scalar1447.csv)
  and [12 extra comparisons](band_extra.json) settle 1,720 of them.
* This finite-band method leaves the signed point
  `(1459,135,606,955,-1)`, representing the support
  `{0,504,853,1324}`. The later result cited above also covers that case.
  The exception belongs to the present method.

The 65 certificates comprise 35 group comparisons, 22 comparisons with
one cosine in each phase weight, five comparisons with merged-column or
singleton bounds, and three comparisons with two cosine harmonics. Their
four JSON files are disjoint, as checked by [inventory.py](inventory.py).
The finite-band proof is complete outside its one stated exception.
The broader search stopped with the five-point list.

## Reproduce

From this directory with assertions enabled, run

```sh
python3 -B verify.py
python3 -B verify_band.py
```

Both commands also work when invoked by absolute path from another
working directory. The first checks all 65 individual certificates. The
second reconstructs the finite cover, checks all 1,708 scalar records
and 12 additional records, and compares the remaining set with the one
exception above. It also compares the subdivision counts against
[cover1447.json](cover1447.json). The standalone [cover checker](cover_check.py)
additionally compares its output with [uniform1447.csv](uniform1447.csv).
Checks do not modify the packaged data.

The [method note](method.md) explains the rational radii, Taylor
majorants, exact coefficient contractions and the source of the cover.
No executable binaries, optimization arrays or build products are
needed for verification.

## Optional numerical work

[search_radius.py](search_radius.py) provides a reproducible local search
for individual radii, starting from a supplied certificate. It uses
NumPy and a limited-memory BFGS iteration with a backtracking line
search. It combines coincident residues before forming its second and
fourth moments. It prints a candidate only after the integer
merged-column checker accepts it.

```sh
python3 -B search_radius.py --plan
python3 -B search_radius.py --index 1 --iterations 30
```

This optional search covers the singleton bounds. It does not regenerate
the exploratory phase-weight or group-selection campaign. The recorded
phase and group coefficients remain independently reproducible from the
JSON certificates. The published work stopped with the five inputs
above, and no failed numerical optimization is used as an exclusion.
