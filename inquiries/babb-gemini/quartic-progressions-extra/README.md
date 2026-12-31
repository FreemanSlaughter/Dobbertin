# Further four-term progression collisions

**Draft checkpoint.** [57 witnesses](witnesses.csv) · [Independent verifier](verify.py)

Each row gives a collision between two distinct translation pairs for
the exponent with support `{0,t,2t,3t}` modulo `n`. The modulus has
binary encoding `(1 << n) + tail`. Coordinates `x,y` are hexadecimal
polynomial-basis integers. Every other column is decimal.

| Degree | 67 | 71 | 73 | 79 | 83 | 89 | 97 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Rows | 17 | 17 | 16 | 4 | 1 | 1 | 1 |

The file excludes the eleven pairs in the
[earlier algebraic search](https://github.com/sneurlax/Dobbertin/tree/58f789e0dadae38ac347c80126b31afd5d0dbaa0/inquiries/babb-gemini/quartic-prog-algebra).
[Companion PR #3](https://github.com/FreemanSlaughter/Dobbertin/pull/3)
leaves [17 rows](companion.csv) in its
[pinned input](https://github.com/sneurlax/Dobbertin/blob/cda7231276d1d37c1025610fcf862979052b1870/inquiries/babb-astra/progressions/remaining.csv).
Only (97,13) in that list appears among these direct witnesses.
The proposed toric rule in PR #2 applies to (89,12). The
[comparison](comparison.csv) therefore marks 15 pairs pending,
conditional on the two submissions. This checker tests applicability
of the rule only. The mixed-volume proof and certificate are separate.
An unsuccessful search gives no evidence of APN.

## Check the saved results

Use standard-library Python 3.10 or newer with assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The checker verifies irreducibility and evaluates the original powers.
It checks the format and sizes of the optional pivot schedules separately.
The collision checks are independent of all search steps.

## Continue the search

The first 54 hits came from derivative walks, grouped by Frobenius
orbits. The walk takes `n t [step_budget]` and prints a row if it
finds a hit. It accepts degrees 67, 71, 73, 79, 83 and 89. A large
budget can take hours. The following example uses GCC and PCLMULQDQ.

```sh
mkdir -p build
g++ -std=c++20 -O3 -mpclmul -msse4.1 search.cpp -o build/walk
build/walk 67 6 4398046511104 > build/walk.csv
```

Three further hits came from solving the second difference for a
fixed increment `z`. The table preserves two interrupted searches as
well. The last column gives the result specifically for the listed
increment. A trial can require several GiB of RAM and substantial CPU time.

| n | t | tail | PACK | ell | s | z | Status |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 79 | 22 | 29 | 5 | 7 | 4 | 10 | Hit |
| 89 | 27 | 105 | 5 | 10 | 3 | 10 | Hit |
| 97 | 13 | 65 | 4 | 15 | 1 | 2 | Hit |
| 89 | 24 | 105 | 5 | 11 | 3 | 6 | Interrupted |
| 109 | 25 | 53 | 4 | 13 | 2 | 6 | Interrupted |

Here `ell·t ≡ ±s mod n`. The saved plans are sequences of two pivot
indices and the expected leading monomial. The optional replay uses
GCC with AVX2, PCLMULQDQ and VPCLMULQDQ. Run in an isolated build
directory for each plan. Substitute the seven numeric entries from
the desired row in the first command.

```sh
set -- 79 22 29 5 7 4 10
dir="build/replay-$1-$2-$7"
mkdir -p "$dir"
g++ -std=c++20 -O3 -march=native -DDEG="$1" -DTAIL="$3" -DPACK="$4" recover.cpp -o "$dir/recover"
gzip -dc "plan-$5-$6.txt.gz" > "$dir/plan-$5-$6.txt"
(cd "$dir" && ./recover "$5" "$7" "$6" > hit.csv)
```

The search code is experimental. It may exit without a witness.
Verify any new output with the `verify(rows)` function in `verify.py`
before extending the published table.
