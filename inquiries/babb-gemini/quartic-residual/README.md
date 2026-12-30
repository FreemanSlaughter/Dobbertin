# Partial sweep in prime degrees 997 through 1193

**Work in progress.** The current calculation partitions the cases left by
the interval and point tests. No theorem for this range is claimed.
The proposed estimate uses the
[ruled-surface calculation](https://github.com/sneurlax/Dobbertin/tree/97b509e1705af2516bf36cf5c237aa303134ad3f/inquiries/babb-gemini/quartic-ruled).

| Stage | Signed cases | File |
| --- | ---: | --- |
| Input after interval and point tests | 2,948,643 | [Subdivision counts](cover.csv) |
| Assigned a shared matrix triple | 2,843,233 | [Choices](choices.csv.gz) and [catalog](catalog.csv) |
| Assigned a scalar fourth moment | 55,815 | [Scalar rows](moments.csv.gz) |
| Awaiting individual disposition | 49,595 | [Pending list](pending.csv.gz) |

The first column of the choices file is a zero-based offset into the
sorted signed cases. Each hexadecimal byte selects a multiplier. Zero
marks a case passed to a later stage. The pending list contains the prime,
the three positions after zero and the sign. The individual search was
interrupted. Its first progress report covered 1,000 candidates and
provided no complete basis file. The checkpoint keeps **all** 49,595
inputs to that search, including every tentative hit.

## Reproduce the checkpoint

Run with standard-library Python 3.10 or newer and assertions enabled.
The verifier reconstructs the chamber, checks the 1,080 matrix triples
and their assigned multipliers, and verifies the scalar rows and the
partition. The final check compares the unresolved set to the saved list.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The optional generator requires C++20 and signed 128-bit integers.
Floating point selects candidate scalar bounds. The checker uses integers.

```sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra generate.cpp -o build/generate
(cd build && ./generate)
cmp cover.csv build/cover.csv
gzip -dc choices.csv.gz | cmp - build/choices.csv
gzip -dc moments.csv.gz | cmp - build/moments.csv
gzip -dc pending.csv.gz | cmp - build/need.csv
```

## Resume the search

NumPy is needed only for the optional searches. The first command
recomputes candidate matrices in a separate file. The second runs
the individual search on the regenerated inputs. Matrix entries can
depend on the numerical library. Allow substantial runtime.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B catalog.py > build/catalog.csv
(cd build && OPENBLAS_NUM_THREADS=1 WORKERS=4 python3 -B ../generate.py)
```

The experimental `gauge_rows` routine is for a future basis file. Before
using any individual results, audit the path and singleton calculations,
check every candidate by integer arithmetic, and reconcile their keys
and the remaining failures with the entire pending list. The current
verifier stops at the saved partition.
