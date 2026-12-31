# Experimental smaller projection thresholds

**Work in progress.** The current
[short-projection paper](https://github.com/sneurlax/Dobbertin/tree/58f789e0dadae38ac347c80126b31afd5d0dbaa0/inquiries/babb-gemini/quartic-short-projection)
uses 6,400,000. Neither of the trial limits here is a proved replacement.

The C++ program tests a proposed table for the odd divisors of each
multiplier up to 188. At a trial limit `L` it allows `h` if every
odd divisor `r > 1` of `h` satisfies `r M(p) ≤ L`, where `p` is
the least prime factor of `r`. Both programs list the candidate values
of `M`. The checker reconstructs the dyadic subdivision with bit masks
for the six pairwise differences. It compares both the depth totals
and the histogram of first successful multipliers.

| Trial limit | Visited boxes | Accepted boxes | Last active depth |
| ---: | ---: | ---: | ---: |
| 1,600,000 | 1,917,129 | 1,657,983 | 14 |
| 1,700,000 | 1,901,281 | 1,644,116 | 13 |

The missing step is to prove that each proposed threshold suffices for
the subfield lift. In particular the tilted grid argument for index 19
needs an exact treatment of the signed offsets. [grid.py](grid.py)
is an exploratory floating-point calculation. The verifier checks only
the two covers conditional on the table.

## Reproduce

Use standard-library Python 3 with assertions enabled. The generator
requires a C++20 compiler and writes the multiplier histogram on stderr.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra generate.cpp -o build/generate
for n in 1600000 1700000
do
  build/generate 188 "$n" > "build/cover-$n.csv" 2> "build/multipliers-$n.csv"
  cmp "cover-$n.csv" "build/cover-$n.csv"
  cmp "multipliers-$n.csv" "build/multipliers-$n.csv"
done
```

To explore proposed grid parameters separately, run `python3 -B grid.py`.
