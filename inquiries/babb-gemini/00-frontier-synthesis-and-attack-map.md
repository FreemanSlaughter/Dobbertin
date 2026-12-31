# Dobbertin Conjecture — Frontier Synthesis, Diagnostic Results, and Attack Map

**Authors:** Joshua Babb & Gemini Orchestrator (Carbon/Neon)

**Assisting:** Dr. Freeman Slaughter (University of South Florida / CypherStack)

**Baseline commit:** `1bde538` (`FreemanSlaughter/Dobbertin`, `main`)

**Research branch** `babb-gemini/inquiries`

> **Historical baseline.** This note records the original hypotheses at `1bde538`. The [current index](README.md) documents subsequent proofs and counterexamples, including the failure of the proposed Poisson ceiling.

---

## 1. Executive Map of the Current Proof Architecture (`1bde538`)

Dr. Slaughter's 21 drafts in `Dobbertin` have already resolved almost every specific conjecture from the two Moore manuscripts and built three reusable geometric/algebraic engines. The table below maps what is settled versus where the true general walls sit.

### 1.1 Settled Classifications and Structural Theorems

| Domain | Status in `Dobbertin` (`1bde538`) | Primary Location |
| --- | --- | --- |
| **Single runs $2^t-1$ (APN)** | Settled for all $n \ge 3$ (independent odd-degree proof also by Cheng–Hu, arXiv:2612.01066v1; even by Göloğlu): only $t \in \{2, (n+1)/2, n-1\}$ (odd $n$) and $t=2$ (even $n$). | `report-V/` |
| **Single runs (Extremal Hankel rank $W(d)$)** | For every prime $n \ge 83$, the 6 lengths $\{4, -3, 1/4, -1/3, 4/3, 3/4\} \bmod n$ tie identically for the largest non-APN single-run rank ($W/q = 71/168 + O(q^{-1/2}) \approx 0.422619$), with gap $> q/10000$ over all other non-APN single runs. | `spectral/ranks.tex` |
| **Binary weight 3 ($x^{2^a+2^b+2^c}$)** | **Completely classified for all $n \ge 3$** (prime and composite, odd and even): APN iff $n \ge 5$ odd and support is a translate of Kasami $K_n = \{0,2,3\}$ ($13$) or Welch $W_n = \{0,1,(n-1)/2\}$. | `cubic-classification/`, `weight-three/` |
| **Affine invariance of Moore kernel distributions $D_j(S)$** | **Proved for all triples** ($|S|=3$) in every dimension over any finite base field (`all-triples/`); **proved for unions of two intervals** in odd prime dimension (`spectral/tworuns.tex`); **disproved for 4 general positions** at $n=17$ (`affine-counterexample/`: $\{0,2,5,13\} \mapsto \{0,1,3,7\}$ drops max nullity from $6$ to $5$). | `all-triples/`, `spectral/`, `affine-counterexample/` |
| **Gold ratios $(2^b+1)/(2^a+1)$** | Classified in every odd degree $n \ge 3$: APN iff at least one index is a unit mod $n$ and $a=0$, $b=0$, $b \equiv \pm 3a$, or $a \equiv \pm 3b \pmod n$. | `gold-duality/`, `cubic-ratios/` |
| **Bounded cyclic support** | Classified for odd primes $n$: up to rotation/inversion, any APN power supported in $\le \max(12, \lfloor n/4 \rfloor)$ consecutive cyclic bits is standard; for $d \le 4095$ outside single runs and Gold/Kasami, $W(d) < 0.383q < W(15)$ for primes $n \ge 79$. | `twelve/`, `derivative-note/`, `report-IV/` |
| **Fixed-size Moore sets** | Binary Moore triples classified in every $n \ge 3$ (exactly coprime 3-term progressions and their complements); fixed cardinality $k \ge 3$ classified for primes $n > (18k)^k$. | `all-triples/`, `moore-triples/` |
| **Even dimensions 44–60 & Weight 4 ($\le 48$)** | Exhaustive computational classifications: all exponents in even $n \in \{44,46,\dots,60\}$ (only Gold, Kasami, Dobbertin); all weight-4 exponents in $n \in [35,44] \cup \{46,48\}$ (only Kasami $57$ when $3 \nmid n$). | `report-II/` (`all/`, `degree58/`, `quartic/`) |
| **Fractional Frobenius templates $P(2^{e_n})/Q(2^{e_n})$** | Effective finite dichotomy (Theorem 1): for large $n$ coprime to $\ell$, failure is equivalent to divisibility by a finite computable set $\mathcal D$, and all large primes fail iff the smooth $\ell$-dimensional collision variety $U_3$ has a $D$-stable geometric component. Exact number-field test for standardness (Theorem 6). Shift-stable component proved for $m + 2^{e_n}$ when $m > 1, m \equiv 1 \pmod 4, \ell \ge 2$ (Theorem 9), settling $13 + 2^{(n+1)/2}$ for all odd $n \ge 3$. | `templates/` |

### 1.2 The Three Core Proof Engines (and Where Barriers Sit)

1. **Engine 1 — Spectral Curves & Twisted-Frobenius Picard Translation** (`spectral/`, `all-triples/`, `gold-duality/`):
   Encodes periodic linearized recurrences (or symmetric polar matrices) as rank-one torsion-free sheaves $\mathcal A$ on a projective integral (or vertical-union) spectral curve $C$, with cyclic shift corresponding to tensoring by $\mathcal L$ and Frobenius generator change corresponding to $\mathrm{Fr}(\mathcal B)\otimes\mathcal B^{-1}\simeq\mathcal L^{h'-h}$ solved via Lang's theorem in $\mathrm{Pic}^0(C)$. Completely bypasses the naive $\ell$-dimensional Betti barrier (`report-IV/source/barrier.tex`), compressing any triple to a 1D curve of width $w \le \sqrt{4n/3}$ with Weil error $2^{O(\sqrt{n})}q^{-1/2} = o(1)$.
   - *Wall:* Breaks for generic 4-position supports (`affine-counterexample/` at $n=17$), though it survives for unions of two intervals (`spectral/tworuns.tex`).
2. **Engine 2 — Fractional Frobenius Covers + Cheng–Hu Weight Cancellation + Wan–Zhang Betti Bounds** (`moore-triples/`, `cubic-classification/`, `templates/`):
   Compresses a support via Minkowski's theorem or fixed template into a smooth $\ell$-dimensional variety $Y$ (or $U_3$) with shift $D^\ell = \mathrm{Fr}_1$. Galois invariance of the minimal polynomial of cohomology eigenvalues forces all non-top weights $w < 2\ell$ with $\ell \nmid w$ to cancel in the trace sum, leaving only weight $\le \ell$ and yielding $|\#\mathrm{Fix}(D^n \mid U_3) - c_n q| \le B_c(U_3)\sqrt{q}$ (completely independent of $\ell$ in the exponent of $q$!).
   - *Wall (Gap 2 in `RESULTS.md`):* Needs (a) geometric monodromy proving $c_1 \ge 1$ (a $D$-stable component of $U_3$) whenever a template fails the number-field standardness test, and (b) uniform dependence of $B_c$ when encoding arbitrary exponents as $n$ varies.
3. **Engine 3 — Binary Hankel Moment Rank $W(d) = \sum_v (r_v \bmod 2)$** (`report-III/`, `report-IV/`, `report-V/`, `derivative-note/`, `spectral/`):
   APN $\iff W(d) = q/2$. For single runs, $W(2^t-1)/q \to c_{w-1}$ peaks at width $w=4$ ($c_3 = 71/168 \approx 0.422619$). For bounded-degree $G_d$ with large monodromy ($A_m$ or decomposable Kasami outer factor), 3-term inclusion-exclusion gives $W(d) < 0.383q < W(15)$.
   - *Wall (Gap 1 in `RESULTS.md`):* Needs a comparison $W(d) < q/2$ (or $W(d) \le W(15)$) for arbitrary multi-run exponents, and a clear formulation for composite and even degrees.

---

## 2. New Diagnostic Findings (`inquiries/babb-gemini/code/`)

All findings below are produced reproducibly by `python3 inquiries/babb-gemini/code/analyze_frontier.py` (using `fast_lab.cpp` compiled with `-O3 -std=c++20 -march=native` into local gitignored `build/`, cross-checked against `templates/standard.py` and `report-III/rank/ranks*.csv`). Full output is logged in `inquiries/babb-gemini/code/frontier_results.txt`.

### 2.1 Gap 1 Discovery: Prime-Dimension Poisson Collapse vs. Composite/Even Local Admissibility

#### (A) Prime-dimension unit censuses ($n = 7, 11, 13, 17, 19, 23$ from `report-III/rank/`)

Separating non-APN single runs ($2^t-1$ and their rotations/inverses) from **all remaining non-APN unit classes** reveals a massive, widening chasm:

| Prime $n$ | Unit classes | APN classes | Max non-APN single run $W/q$ | Max non-APN non-run $W/q$ | Gap (run $-$ non-run) | Excess over $(1-e^{-1})/2$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 10 | 6 | 0.390625 | 0.171875 | 0.218750 | $-0.144185$ |
| 11 | 90 | 12 | 0.424805 | 0.381836 | 0.042969 | $+0.065776$ |
| 13 | 316 | 14 | 0.411133 | 0.376221 | 0.034912 | $+0.060160$ |
| 17 | 3,856 | 18 | 0.423737 | 0.341248 | 0.082489 | $+0.025187$ |
| 19 | 13,798 | 20 | 0.423389 | 0.328587 | 0.094803 | $+0.012526$ |
| 23 | 178,482 | 24 | **0.422851** | **0.321464** | **0.101387** | **$+0.005404$** |

**Structural explanation of the $> 0.10\,q$ chasm:**
- For a single run $d = 2^t-1$, the derivative equation $(x^{2^t}+x)/(x^2+x) = v$ rearranges to an $\mathbb{F}_2$-linearized trinomial $x^{2^t} + v x^2 + (1+v)x = 0$. Every nonempty fiber has size $r_v = 2^{j-1}-1 \in \{1, 3, 7, 15, \dots\}$ — **never even**. Thus $W(2^t-1)$ equals the entire image cardinality ($\sim c_3 q = \frac{71}{168} q \approx 0.422619\,q$ at width 4; $\sim c_\infty q \approx 0.422424\,q$ generically).
- For any non-APN power whose derivative fibers are *not* constrained to affine subspaces of odd reduced size, a random-map / $S_m$-monodromy fiber size $r_v$ follows $\mathrm{Poisson}(1/2)$, whose odd-parity probability is
  $$\mathbb{P}(R \text{ is odd}) = \frac{1 - e^{-1}}{2} \approx 0.31606028.$$
  Every fiber with $r_v = 2$ (asymptotic density $\frac{e^{-1/2}}{8} \approx 0.0758$) contributes $0$ to $W(d)$ instead of $1$. Across all $8,210,080$ units at $n = 23$, even the single highest non-run class (`d = 178993`, `W = 2696636`) sits at $0.321464\,q$ — only $+0.0054\,q$ above the Poisson baseline and $> 0.101\,q$ below the single-run ceiling. (Notably, #3 at $n = 23$ is $d = 4099 = 3 + 2^{12}$ at $0.321173\,q$, and #5 has $d^{-1} = (2^{22}-1) - 2^{20}$ — a single run with a single bit flipped — which immediately drops from $0.42285\,q$ down to $0.32060\,q$!)

#### (B) Composite & even dimensions ($5 \le n \le 16$, ALL exponents: units, non-units, and locally admissible)

Running `fast_lab all_ranks 5 16` across **every** equivalence class $1 \le d \le 2^n-2$ (units and non-units) uncovered a decisive phenomenon explaining Freeman's remark in `RESULTS.md` (*"Composite degrees require their own argument"*):

1. **Unfiltered, $W(d) \le W(15)$ fails dramatically in both even and odd-composite dimensions:**
   - *Even dimensions $n = 2m$:* Even-Niho units ($d \equiv 2^j \pmod{2^m-1}$, e.g. at $n=16$, unit $d = 7399 \equiv 4 \pmod{255}$ gives $W(7399) = 32640 = \frac{q}{2} - \frac{\sqrt{q}}{2} = 0.49805\,q$) and polar-circle non-units $k(2^m-1)$ (e.g. $n=16$, $d \in \{765, 1275, 1785\}$ gives $W = 32642 = 0.49808\,q$) approach $\frac{1}{2}q - O(\sqrt{q})$! Similarly $d=457$ (unit, $d \equiv 2^4 \pmod{63}$) at $n=12$ gives $0.43750\,q$, and $d=241, 3857$ (units) at $n=16$ give $0.47058\,q, 0.46875\,q$.
   - *Odd composite $n = 9$:* Non-unit $d = 77 = 7 \cdot 11$ achieves $W(77) = 220 = 0.42969\,q$, beating both $W(15) = 210$ ($0.41016\,q$) and the maximum single run $W(7) = 212$ ($0.41406\,q$). At $n = 15$, unit $d = 529 = 1 + 2^4 + 2^9$ (which reduces to Frobenius $2 \bmod 31$ on $\mathbb{F}_{32}$ and $4 \bmod 7$ on $\mathbb{F}_8$) reaches $0.40607\,q$, far above Poisson$(1/2)$.

2. **Local admissibility restores the exact prime-dimension gap across ALL composite and even dimensions:**
   Call $d \in [1, 2^n-2]$ **locally admissible** if it satisfies the two elementary necessary APN conditions:
   - *(i) GCD law:* $\gcd(d, 2^n-1) = 1$ (odd $n$) or $3$ (even $n$). (Proof: $D_1(x^d)=0$ has exactly $(g-1)/2$ nonbinary unordered-pair solutions $x = \zeta/(\zeta+1)$ for $\zeta \in \mu_g \setminus \{1\}$, forcing $g \le 3$; and on $\mathbb{F}_4 \subset \mathbb{F}_{2^{2m}}$, APN forces $3 \mid d$.)
   - *(ii) Proper-subfield restriction:* $x^d|_{\mathbb{F}_{2^m}}$ is APN on $\mathbb{F}_{2^m}$ for every proper divisor $2 \le m < n$ of $n$.

   Imposing local admissibility eliminates **every single** high-rank composite/even spoiler (100% of true APN classes pass the assertion):

| $n$ | Parity / Type | Unfiltered max non-run $W/q$ | **Locally-admissible max non-run $W/q$** | Admissible non-APN non-runs | Admissible max non-APN single run $W/q$ |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 6 | even ($2\cdot 3$) | 0.37500 | *(none)* | 0 | *(none)* |
| 8 | even ($2^3$) | 0.47656 | **0.40625** | 4 | 0.39063 |
| 9 | odd comp ($3^2$) | 0.42969 | **0.35938** | 6 | *(none)* |
| 10 | even ($2\cdot 5$) | 0.48438 | **0.38672** | 19 | 0.43164 |
| 11 | prime | 0.38184 | **0.38184** | 71 | 0.42481 |
| 12 | even ($2^2\cdot 3$) | 0.49268 | **0.37061** | 21 | *(none)* |
| 13 | prime | 0.37622 | **0.37622** | 293 | 0.41113 |
| 14 | even ($2\cdot 7$) | 0.49609 | **0.37695** | 224 | 0.41724 |
| 15 | odd comp ($3\cdot 5$) | 0.40607 | **0.35687** | 365 | *(none)* |
| 16 | even ($2^4$) | **0.49808** | **0.33740** | 376 | 0.41809 |

**Takeaway for Gap 1:** At $n = 16$, local admissibility drops the non-run ceiling from $0.49808\,q$ straight down to **$0.33740\,q$** — lying on the *exact same* curve toward $(1-e^{-1})/2 \approx 0.31606\,q$ as prime dimensions ($0.34125\,q$ at $n=17$, $0.32859\,q$ at $n=19$, $0.32146\,q$ at $n=23$). Thus the right general form of the Extremal Rank Conjecture for *every* dimension $n$ (not just primes) is: **for every locally-admissible non-APN exponent outside single runs, $W(d)/q \le (1-e^{-1})/2 + o(1) < 71/168$**.

---

### 2.2 Weight-4 APN Census ($4 \le n \le 30$, complementing `report-II/quartic/`)

`fast_lab weight4 4 30` enumerated every rotation-canonical 4-element support $\{0,a,b,c\} \subset \mathbb{Z}/n$ (exact full-field verification for $4 \le n \le 24$; $2^{20}$-sample collision search for $25 \le n \le 30$) and verified every survivor with `templates/standard.py`:
- **0 non-standard survivors** across all $4 \le n \le 30$.
- **Small-$n$ sporadic standard coincidences ($n \le 13$):**
  - $n=5$: $\{0,1,2,3\}$ ($d=15$, Inverse).
  - $n=7$: all 5 orbits are standard ($15, 27, 43$ = inverse Gold; $23$ = inverse Niho; $29$ = Niho).
  - $n=8$: $\{0,1,2,5\}$ ($d=39$, rotation of Kasami $57$, $k=3$).
  - $n=9$: $\{0,1,3,4\}$ ($d=27$, inverse Welch).
  - $n=11$: $\{0,1,3,5\}$ ($d=43$, inverse Kasami $k=4$) and $\{0,3,4,5\}$ ($d=57$, Kasami $k=3$).
  - $n=13$: $\{0,1,2,6\}$ ($d=71$, Niho) and $\{0,3,4,5\}$ ($d=57$, Kasami $k=3$).
- **Regime $n \ge 14$ ($14 \le n \le 30$, matching `report-II/quartic/` for $n \in [35,44] \cup \{46,48\}$):**
  The **sole** weight-4 APN orbit in **every** dimension $n \ge 14$ is **Kasami $d = 57 = \{0,3,4,5\}$** when $3 \nmid n$, and **no weight-4 APN power exists** when $3 \mid n$.
- **Key structural contrast with weight 3 (`cubic-classification/`):**
  1. Weight 3 had *two* infinite families (Kasami $13$ and moving-bit Welch $2^{(n-1)/2}+3$), and *no* even-dimension survivors because Kasami $k=2$ requires $\gcd(2,n)=1$.
  2. Weight 4 has **only one** infinite family (fixed-span Kasami $57$, $k=3$), with **no** moving-bit standard family at all for $n \ge 14$ — yet $57$ survives in **even dimensions $n \equiv 2, 4 \pmod 6$** ($3 \nmid n$), so an all-dimension weight-4 theorem must handle even dimensions too (where subfield gluing uses $\mathbb{F}_4$, forcing $\sum_{i \in S} 2^i \equiv 0 \pmod 3$, i.e. the four indices must split as **2 even and 2 odd**!).
  - *Immediate parity bonus in even $n$:* Since $2^i \equiv (-1)^i \pmod 3$, $3 \mid (1 + 2^a + 2^b + 2^c)$ holds iff **exactly two of $\{0,a,b,c\}$ are even and two are odd** — immediately cutting even-dimension weight-4 candidates by $5/8$ before any geometry!

---

### 2.3 Gap 2 Probe: $\ell = 2$ Half-Frobenius Templates $a + b \cdot 2^{(n+1)/2}$

Testing 18 templates $P(T) = a + b T, Q(T) = 1$ at $\ell = 2$ across odd $5 \le n \le 29$ (`frontier_results.txt`):
- `templates/standard.py` flags **exactly three** as eventually standard:
  - $1 + T$ (Gold, $j=1$),
  - $3 - T$ (Kasami, $j=1$, since $1 - \sqrt{2} + 2 = 3 - \sqrt{2}$),
  - $1 + 3T$ (Welch, $j=1$).
  All three are verified APN across all odd $5 \le n \le 19$ with zero collisions through $n=29$.
- **All 15 nonstandard templates** — including $m + T$ for $m \equiv 3 \pmod 4$ ($m = 3, 7, 11, 15$), $m + T$ for $m \equiv 1 \pmod 4$ ($m = 5, 9, 13$), $1 + mT$ ($m = 5, 7, 9, 11$), $1 - 3T$, $5 - T$, $7 - T$, and $3 + 5T$ — fail APN in every odd dimension $n \ge 15$ (with sporadic small-$n$ coincidences like $1 + 7T$ at $n=13$ giving $897$, a rotation of Niho/Kasami, and $15 + T$ at $n=9$ giving $47$) and their Hankel ranks $W(d_n)/q$ all settle tightly around the Poisson$(1/2)$ density $\approx 0.316$.
- **Where `templates/monodromy.tex` Theorem 9 stops:** Freeman's proof of a $D$-stable component of $U_3$ for $P = m + T, Q = 1$ ($\ell \ge 2$) assumes $m \equiv 1 \pmod 4$ solely to make $e = 2^{v_2(m-1)} \ge 4$ so that $A_0(x_j), B_0(x_j)$ remain squares under the base change $X \mapsto s' = X^2$ (giving conormal $da_j$ for $\mathcal B_j = \overline{\mathbf H(C_j)}$ and $O(u^e)$ Taylor suppression of $x_{j+1}$). When $m \equiv 3 \pmod 4$, $e = 2$, so $A_0, B_0$ are only squares, not fourth powers — meaning the ramification order and branch-locus separation at $C_j$ require a refined local expansion (while the number-field test shows $m + \theta$ is *never* standard for *any* odd $m > 1, \ell \ge 2$, since $|N_{\mathbb{Q}(\theta)/\mathbb{Q}}(m+\theta)| = m^\ell \pm 2 \ge 7$ prevents $R^{-1} \in \mathbb{Z}[\theta]$).

---

## 3. Three Concrete Next Proof Tracks

Rather than chasing abstract formalisms, here are the three sharpest mathematical targets immediately adjacent to `1bde538`:

### Track 1 (Immediate Theorem — Gap 2 / `templates/monodromy.tex`)
**Goal:**
1. Remove the $m \equiv 1 \pmod 4$ restriction in Theorem 9 of `templates/monodromy.tex`, proving a $D$-stable component of $U_3$ for $P = m + T, Q = 1$ for **every odd $m > 1$ and $\ell \ge 2$** (settling $m \equiv 3 \pmod 4$ as well).
2. Classify **all $\ell = 2$ binomial templates $P(T) = a + b T, Q(T) = 1$** ($a, b$ odd, $P(\sqrt{2}) \ne 1$) by proving $U_3$ has a $D$-stable component whenever $(a,b) \notin \{(1,1), (3,-1), (1,3)\}$ (plus sign/reciprocal equivalents).
- **Why this is high-leverage:** The family $a + b\sqrt{2}$ is the simplest non-trivial slice of Gap 2 that genuinely contains **three** distinct standard exceptions (Gold $1+\sqrt{2}$, Kasami $3-\sqrt{2}$, Welch $1+3\sqrt{2}$). Seeing the exact mechanism by which the collision cover $U_3$ splits (destroying $D$-stability) at precisely $(1,1), (3,-1), (1,3)$ — and stays $D$-stable everywhere else — directly exposes the blueprint for general $(\ell, P, Q)$.

### Track 2 (All-Dimension Weight-4 Theorems — Extending `cubic-classification/` & `report-II/quartic/`)
**Goal:** Move from Report II's finite weight-4 computations ($n \le 48$) to all-dimension classification theorems:
1. **Two-run / structured weight-4 families first:**
   - $S = \{0, 1, t, t+1\} \leftrightarrow d = 3(2^t + 1)$ (product of two Gold exponents! Note `spectral/tworuns.tex` already proves affine invariance of its linearized kernel distribution in prime dimension, and $D_1(x^{3(2^t+1)})$ has low algebraic structure).
   - $S = \{0, 1, 2, t\} \leftrightarrow d = 7 + 2^t$ (single run of length 3 plus a moving bit — connects directly to Track 1 at $t = (n+1)/2$, where $7 + 2^{(n+1)/2}$ is the first $m \equiv 3 \pmod 4$ case!).
2. **General weight-4 via Minkowski $\mathbb{Z}^4$ compression into $U_3$:**
   Compressing $\{0,a,b,c\}$ by $\ell$ into span $s \lesssim n^{3/4}$ produces a fractional Frobenius template $P(T) = 1 + T^r + T^s + T^u, Q = 1$; combined with subfield gluing (including the $2$-even/$2$-odd parity rule in even $n$ and the fact that Kasami $57 = \{0,3,4,5\}$ is the unique surviving pattern for $n \ge 14$), this mirrors `cubic-classification/`.

### Track 3 (Gap 1 — Quantitative $r_v = 2$ Fiber Lower Bound & Locally-Admissible Extremal Rank)
**Goal:** Formalize the **Locally-Admissible Extremal Rank Conjecture** across *all* dimensions $n$ (not just primes) and prove $W(d) < (\frac{71}{168} - \varepsilon)q$ for broader multi-run families (e.g. arbitrary signed fractions with moderate denominator, or two-run exponents $2^a - 1 + 2^b(2^c - 1)$) by bounding the density of **exact-2 fibers** ($r_v = 2$, which vanish mod 2 in $W(d)$) whenever the derivative map does not linearize into a trinomial Moore pencil.

---

## 4. Verification Commands

From `/home/user/src/math-research/Dobbertin-babb-gemini`:

```bash
# 1. Verify upstream frontier packages untouched
(cd templates && sha256sum -c SHA256SUMS && python3 standard.py --self-test && python3 verify_offset.py)
(cd all-triples && sha256sum -c SHA256SUMS)

# 2. Rebuild and run the complete frontier diagnostic suite
python3 inquiries/babb-gemini/code/analyze_frontier.py
```
