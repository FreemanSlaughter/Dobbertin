# Two weight-four families in all dimensions

[Draft](moving.pdf) · [LaTeX](moving.tex) · [General coefficient appendix](fixed.tex) · [Witnesses](witnesses.csv)

Theorem 1 classifies the weight-four powers \(7+2^t\) and \(13+2^t\) for every \(n\ge4\). From dimension 14 onward the only APN case is \(7+2^{n-3}\) with \(3\nmid n\), a rotation of the Kasami exponent 57. The small-dimensional exceptions appear on page one.

Theorem 13 covers any fixed odd \(m>1\) for which \(m-1\) is not a power of two. Set \(w=\operatorname{bitlength}(m)\), \(\alpha=4w+4\) and \(C=\max(16w^2,7(\alpha+10w))\). For prime \(n>10\alpha\) or arbitrary \(n>10C\), the only APN shifts for \(m+2^t\) are the Gold and Kasami integer representatives listed by the signed-shift test in the appendix, with index coprime to \(n\). The proof includes the exceptional branch-image identity at \(\ell=2,\ 2^s=m(m-1)+2^{v_2(m-1)}\) and a local component argument for zero residues.

## Independent verification

Run from this directory with Python 3.10 or newer and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier uses only the standard library. It recomputes the full induction tables through degree 16, checks all numerical decisions in the finite reduction and evaluates both Wan–Zhang series on 9,946 degree lists. It independently checks the defining field and four direct powers for each of the 737 derivative collisions, through degree 171.

| Fixed coefficient | Integer estimate | Twisted estimate | Witnesses |
| --- | ---: | ---: | ---: |
| 7 | 2,282 | 2,610 | 291 |
| 13 | 1,690 | 1,733 | 446 |

The CSV header is `m,n,t,tail,x,y`. The last two fields are hexadecimal and the others are decimal. Bit \(i\) is the coefficient of \(Z^i\) in the polynomial basis modulo \(Z^n+\mathrm{tail}(Z)\). No search trace or program output is needed to validate a collision.

## Optional regeneration

The C++20 generator requires an x86-64 processor supporting PCLMULQDQ and a compiler such as GCC. Generation is considerably slower than verification. The task list is derived from the proof and includes the field tail, length and signed residue chosen for each search. No input from the witness file is needed.

```sh
mkdir -p build
g++ -O3 -march=native -std=c++20 search.cpp -o build/search
python3 verify.py --tasks > build/tasks
(printf 'm,n,t,tail,x,y\n' && build/search < build/tasks) > build/regenerated.csv
cmp witnesses.csv build/regenerated.csv
```

For faster generation, a hardware-tuned build of GF2X 1.3.0 can multiply the packed polynomials. With its headers and library installed, substitute the following compilation command.

```sh
g++ -O3 -march=native -std=c++20 -DWITH_GF2X search.cpp -lgf2x -o build/search
```

The default build implements all polynomial arithmetic internally. Both routes use the same deterministic elimination, trial order and factor splitting. Search failure establishes no positive case.

## Rebuilding the draft

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build moving.tex || exit 1
done
```

The draft and certificates have undergone internal adversarial review. External peer review is pending.
