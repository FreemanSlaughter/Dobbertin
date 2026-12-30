# Interrupted fixed-difference experiment

This is work in progress for the remaining progression pair $(103,9)$.
The [source](search.cpp) is an experimental copy of the
[fixed-difference search](../../short/search.cpp) with an optional
checkpoint between the Frobenius remainder and polynomial gcd.

For degree 67 and step 6, writing then reading the checkpoint reproduced
a directly checked collision. Reading the checkpoint with a different
difference mask was rejected. The native binary format is experimental
and machine dependent. Checkpoint files are build products and are
excluded from Git.

The long degree-103 pilots used masks 2 and 14 and a polynomial of
degree 33,619,968. A later run reached the gcd phase, and was interrupted
before it produced a checked result. The independent difference-mask
scheduler in [prepare.py](prepare.py) was also interrupted. This package
supplies no exclusion of $(103,9)$ and makes no exhaustive-search claim.

The scheduler expects to run from the progression directory with its
executable at the local ignored path `build/n103/checkpoint`. It imports
the existing independent field verifier and selects masks outside the
same orbit under squaring, inversion and translation by one. Its worker
count and memory gate are experimental parameters. Building with
`WITH_GF2X` requires the external GF2X library, as in the main
fixed-difference search.

The code, small completed checks and stopping point are preserved for
a future run. No background campaign is restarted by this package.
