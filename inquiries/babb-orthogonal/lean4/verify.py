"""Replay finite checks in Python. Pass --live to build and query Lean as well."""
import argparse
import csv
import io
import itertools
import math
import re
import shutil
import subprocess
from collections import Counter, deque
from pathlib import Path

HERE = Path(__file__).resolve().parent
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def audit_lines(output, expected):
    """Require one named axiom report per project declaration."""
    reports = {}
    for line in output.splitlines():
        m = re.fullmatch(
            r"'Orthogonal\.(\w+)' (?:does not depend on any axioms|"
            r"depends on axioms: \[([^\]]*)\])", line)
        assert m, line
        name, used = m.groups()
        assert name not in reports, name
        deps = set(used.split(", ")) if used else set()
        assert deps <= ALLOWED, (name, deps)
        reports[name] = deps
    assert list(reports) == expected
    return reports


def check_lean(live):
    declarations = []
    modules = sorted((HERE / "Orthogonal").glob("*.lean"))
    imports = (HERE / "Orthogonal.lean").read_text().splitlines()
    assert sorted(imports) == sorted("import Orthogonal." + f.stem for f in modules)
    for path in modules:
        source = path.read_text()
        assert not re.search(r"\b(sorry|admit|native_decide|axiom|unsafe|extern)\b", source)
        declarations += re.findall(
            r"^(?:@\[[^\]\n]+\]\s*)?(theorem|def)\s+(\w+)", source, re.M)
    names = [name for _, name in declarations]
    assert len(names) == len(set(names))
    audit = "import Orthogonal\n\n" + "".join(
        "#print axioms Orthogonal." + name + "\n" for name in names)
    assert (HERE / "Audit.lean").read_text() == audit
    saved = audit_lines((HERE / "axioms.txt").read_text(), names)
    if live:
        lake = shutil.which("lake") or str(Path.home() / ".elan/bin/lake")
        subprocess.run([lake, "build"], cwd=HERE, check=True)
        current = subprocess.check_output(
            [lake, "env", "lean", "Audit.lean"], cwd=HERE, text=True)
        assert audit_lines(current, names) == saved
    counts = Counter(kind for kind, _ in declarations)
    return counts["theorem"], counts["def"]


def check_digits():
    complements = products = units = 0
    for n in range(2, 11):
        M = (1 << n) - 1
        for u in range(M + 1):
            assert (M - u).bit_count() + u.bit_count() == n
            complements += 1
        for d in range(1, M):
            if math.gcd(d, M) != 1:
                continue
            gains, layers = [], []
            for j in range(1, M):
                r = (d * j) % M
                neg = (-d * j) % M
                assert 0 < r < M and neg == M - r
                gain = r.bit_count() - j.bit_count()
                layer = j.bit_count() + neg.bit_count()
                assert layer + gain == n
                if n % 2:
                    assert (layer >= (n + 1) // 2) == (gain <= (n - 1) // 2)
                gains.append(gain)
                layers.append(layer)
                products += 1
            assert min(layers) + max(gains) == n
            units += 1
    return complements, products, units


def signed_group(n):
    elements = []
    for p in itertools.permutations(range(n)):
        for signs in range(1 << n):
            f = tuple(2 * p[i] + (b ^ ((signs >> i) & 1))
                      for i in range(n) for b in (0, 1))
            assert all(f[x ^ 1] == f[x] ^ 1 for x in range(2 * n))
            elements.append(f)
    index = {p: i for i, p in enumerate(elements)}
    assert len(index) == math.factorial(n) * (1 << n)
    assert elements[0] == tuple(range(2 * n))
    table = [[index[tuple(p[x] for x in q)] for q in elements] for p in elements]
    return elements, table


def subgroups(table):
    """Adjoin every missing element to each subgroup found so far."""
    found = {frozenset([0])}
    pending = deque(found)
    while pending:
        group = pending.popleft()
        yield group
        for extra in range(len(table)):
            if extra in group:
                continue
            gens = group | {extra}
            todo = list(gens)
            closed = set(gens)
            while todo:
                x = todo.pop()
                for y in gens:
                    z = table[x][y]
                    if z not in closed:
                        closed.add(z)
                        todo.append(z)
            larger = frozenset(closed)
            if larger not in found:
                found.add(larger)
                pending.append(larger)


def check_cosets(n):
    perm, table = signed_group(n)
    fix = [sum(x == y for x, y in enumerate(p)) for p in perm]
    n_groups = total = transitive = zero = balanced = 0
    for G in subgroups(table):
        n_groups += 1
        trans = len({perm[g][0] for g in G}) == 2 * n
        eligible = {(i, j) for i in range(2 * n) for j in range(2 * n)
                    if i // 2 != j // 2}
        orbits = []
        while eligible:
            i, j = min(eligible)
            orbit = {(perm[g][i], perm[g][j]) for g in G}
            assert orbit <= eligible
            eligible -= orbit
            orbits.append(orbit)
        for k, s in enumerate(perm):
            coset = {table[g][k] for g in G}
            if k != min(coset) or coset != {table[k][g] for g in G}:
                continue
            total += 1
            stable = sum({(s[i], s[j]) for i, j in orbit} == orbit for orbit in orbits)
            f = [fix[z] for z in coset]
            assert all(x % 2 == 0 for x in f)
            assert sum(x * (x - 2) for x in f) == stable * len(G)
            assert (stable > 0) == (max(f) >= 4)
            zero += stable == 0
            if trans:
                transitive += 1
                assert sum(f) == len(G)
                if stable == 0:
                    balanced += 1
                    assert f.count(0) == f.count(2) == len(G) // 2
    return n_groups, total, transitive, zero, balanced


def parity(p):
    return sum(x > y for i, y in enumerate(p) for x in p[:i]) % 2


def lift(p, mask):
    return tuple(2 * j + (b ^ ((mask >> i) & 1))
                 for i, j in enumerate(p) for b in (0, 1))


def compose(p, q):
    return tuple(p[i] for i in q)


def linear_models(q):
    """All invertible two-by-two matrices, acting on q + 1 lines.

    For q = 3 retain the sign on each actual vector. For q = 5
    use the uniform sign given by the square class of the determinant.
    """
    reps = [(1, i) for i in range(q)] + [(0, 1)]
    label = {((a * x) % q, (a * y) % q): (i, a)
             for i, (x, y) in enumerate(reps) for a in range(1, q)}
    assert len(label) == q*q - 1
    out = set()
    for a, b, c, d in itertools.product(range(q), repeat=4):
        det = (a * d - b * c) % q
        if not det:
            continue
        images = [label[((a*x + b*y) % q, (c*x + d*y) % q)] for x, y in reps]
        p = tuple(j for j, _ in images)
        if q == 3:
            if det != 1:
                continue
            mask = sum((k == 2) << i for i, (_, k) in enumerate(images))
        else:
            assert q == 5
            mask = ((1 << (q + 1)) - 1) * (det in (2, 3))
        out.add(lift(p, mask))
    assert len(out) == (24 if q == 3 else 120)
    return out


def check_signed(n):
    """Check each coset G t once, including nonnormalizing shifts."""
    points = tuple(range(n))
    perms = list(itertools.permutations(points))
    alt = {p for p in perms if not parity(p)}
    full = (1 << n) - 1
    signed = [lift(p, mask) for p in perms for mask in range(1 << n)]
    base = {g: tuple(i // 2 for i in g[::2]) for g in signed}
    signs = {g: sum((b & 1) << i for i, b in enumerate(g[::2])) for g in signed}
    fixed = {g: [i for i, j in enumerate(base[g]) if i == j] for g in signed}
    observed = {g: sum(i == j for i, j in enumerate(g)) for g in signed}
    for g in signed:
        assert lift(base[g], signs[g]) == g
        assert observed[g] == 2 * sum(not (signs[g] >> i & 1) for i in fixed[g])
    if n <= 3:
        elements, table = signed_group(n)
        groups = [{elements[g] for g in G} for G in subgroups(table)
                  if len({elements[g][0] for g in G}) == 2 * n]
    elif n in (4, 5):
        groups = [{lift(p, full * parity(p)) for p in perms},
                  {lift(p, m) for p in alt for m in (0, full)}]
        if n == 4:
            groups += [linear_models(3), set(signed)]
    else:
        assert n == 6
        groups = [linear_models(5)]
    faithful = triples = cosets = normalizing = thin_total = both = 0
    for G in groups:
        assert {g[0] for g in G} == set(range(2 * n))
        assert all(compose(g, h) in G for g in G for h in G)
        P = {base[g] for g in G}
        W = {signs[g] for g in G if base[g] == points}
        faithful += W == {0}
        assert len(G) == len(P) * len(W)
        triple = n >= 4 and len({p[:3] for p in P}) == n*(n-1)*(n-2)
        triples += triple
        if n == 6:
            assert triple and not alt <= P
        image = {}
        for i, j in itertools.combinations(points, 2):
            pair = (1 << i) | (1 << j)
            image[pair] = {signs[g] & pair for g in G if i in fixed[g] and j in fixed[g]}
            if triple:
                assert pair in image[pair]
        todo = set(signed)
        normal_thin = 0
        for t in signed:
            if t not in todo:
                continue
            coset = {compose(g, t) for g in G}
            assert coset <= todo
            todo -= coset
            normal = coset == {compose(t, g) for g in G}
            counts = Counter(observed[z] for z in coset)
            thin = max(counts) <= 2
            assert sum(v * k for k, v in counts.items()) == len(G)
            if thin:
                assert counts[0] == counts[2] == len(G) // 2
            # On a fixed ordered pair the signs of all transports
            # must be a single translate of the two-point image.
            local = {p: set() for p in image}
            opposite = True
            for z in coset:
                for i, j in itertools.combinations(fixed[z], 2):
                    pair = (1 << i) | (1 << j)
                    m = signs[z] & pair
                    local[pair].add(m)
                    opposite &= m != 0 and m != pair
            for pair, choices in local.items():
                if choices:
                    offset = min(choices)
                    assert choices == {offset ^ m for m in image[pair]}
            assert thin == all(0 not in choices for choices in local.values())
            if W != {0}:
                assert thin == (opposite and all(
                    not choices or all((m & pair) in (0, pair) for m in W)
                    for pair, choices in local.items()))
                if alt <= P:
                    diag = W == {0, full}
                    odd = P == alt and parity(base[t]) == 1
                    predicted = (n == 1 or n == 2 and diag and opposite
                                 or n == 3 and odd or n == 4 and odd and diag and opposite)
                    assert thin == predicted
            elif alt <= P:
                assert not thin or (n == 3 and P == set(perms))
                reverse_coset = {tuple(i ^ 1 for i in g) for g in G}
                assert (thin and normal) == (n == 3 and coset == reverse_coset)
            if triple:
                assert not thin and max(len(fixed[z]) for z in coset) >= 3
            cosets += 1
            if n == 4 and P == alt and W == {0, full}:
                split = all(signs[g] in (0, full) for g in G)
                # diag(-1, 1) acts as i -> -i and reverses the finite pairs.
                witness = lift((0, 2, 1, 3), 0 if split else 0b0111)
                if witness in coset:
                    assert normal and thin == (not split)
                    if split:
                        assert observed[witness] == 4
            normalizing += normal
            thin_total += thin
            normal_thin += thin and normal
        assert not todo
        if n == 4 and P == alt and W == {0, full}:
            # Same projection and kernel, different lifts.
            split = all(signs[g] in (0, full) for g in G)
            assert normal_thin == (0 if split else 1)
        both += normal_thin
    return len(groups), faithful, triples, cosets, normalizing, thin_total, both


def spaces(n):
    """Generate binary subspaces by adjoining one vector and its whole coset."""
    found = {frozenset([0])}
    pending = deque(found)
    while pending:
        W = pending.popleft()
        yield W
        for v in range(1 << n):
            if v in W:
                continue
            larger = W | {w ^ v for w in W}
            if larger not in found:
                found.add(larger)
                pending.append(larger)


def check_flips(n):
    vectors = range(1 << n)
    all_bits = (1 << n) - 1
    bits = [1 << i for i in range(n)]
    perms = [tuple(sum(1 << p[i] for i in range(n) if (v >> i) & 1)
                   for v in vectors) for p in itertools.permutations(range(n))]
    total = active = cases = primitive = 0
    for W in spaces(n):
        total += 1
        blocks = {sum(j for j in bits if all(bool(w & i) == bool(w & j) for w in W))
                  for i in bits}
        assert sum(map(int.bit_count, blocks)) == n
        autos = [p for p in perms if {p[w] for w in W} == W]
        assert all(p[B] in blocks for p in autos for B in blocks)
        trans = {p[1] for p in autos} == set(bits)
        prim = trans and not any(
            all(not (B & p[B]) or p[B] == B for p in autos)
            for B in vectors if B & 1 and 1 < B.bit_count() < n)
        if prim and not W <= {0, all_bits}:
            primitive += 1
            assert blocks == set(bits)
        if any(not any(w & i for w in W) for i in bits):
            continue
        active += 1
        for i, j in itertools.combinations(bits, 2):
            if not any(i & B and j & B for B in blocks):
                assert {w & (i | j) for w in W} == {0, i, j, i | j}
        for F in vectors:
            # F is a possible set of fixed base letters. Even impossible F are tested.
            k = F.bit_count()
            same = any(F & B == F for B in blocks)
            for s in vectors:
                law = all((F & ~(s ^ w)).bit_count() <= 1 for w in W)
                assert law == (k <= 1 or (k == 2 and same and (s & F).bit_count() == 1))
                cases += 1
    return total, active, cases, primitive


def field(n):
    """Find the first binary modulus for which X has a full nonzero cycle.

    The polynomial quotient has 2^n residue classes. A full cycle puts every
    nonzero element in the unit group, which certifies the field and generator.
    """
    q = 1 << n
    for f in range(q + 1, 2 * q, 2):
        exp = []
        log = [None] * q
        x = 1
        while x and log[x] is None:
            log[x] = len(exp)
            exp.append(x)
            x <<= 1
            if x >= q:
                x ^= f
        if x == 1 and len(exp) == q - 1:
            assert set(exp) == set(range(1, q))
            return f, exp, log
    raise AssertionError(n)


def check_field(n):
    q, M = 1 << n, (1 << n) - 1
    f, exp, log = field(n)

    def power(x, d):
        return exp[(log[x] * d) % M] if x else 0

    def mobius(x):
        assert x and x != 1
        return exp[(log[x] - log[x ^ 1]) % M]

    subs = [(m, [x for x in range(q) if power(x, 1 << m) == x])
            for m in range(1, n) if n % m == 0]
    for m, S in subs:
        assert len(S) == (1 << m)
        assert all((x ^ y) in S for x in S for y in S)
    n_apn = n_sub = 0
    for d in range(1, M + 1):
        F = [power(x, d) for x in range(q)]
        D = [F[x] ^ F[x ^ 1] for x in range(q)]
        zeros = {x for x in range(q) if D[x] == 0}
        roots = {x for x in range(q) if F[x] == 1}
        g = math.gcd(d, M)
        assert len(roots) == g and not {0, 1} & zeros
        assert {mobius(x) for x in zeros} == roots - {1}
        assert {mobius(x) for x in roots - {1}} == zeros
        assert len(zeros) == g - 1
        assert len({frozenset((x, x ^ 1)) for x in zeros}) == (g - 1) // 2
        apn = max(Counter(D).values()) <= 2
        for a in range(1, q):
            counts = Counter(F[x] ^ F[x ^ a] for x in range(q))
            assert all(c % 2 == 0 for c in counts.values())
            assert (max(counts.values()) <= 2) == apn
        if apn:
            n_apn += 1
            assert g == (1 if n % 2 else 3)
            for _, S in subs:
                for a in S[1:]:
                    assert max(Counter(F[x] ^ F[x ^ a] for x in S).values()) <= 2
                n_sub += 1
    return f, M, n_apn, n_sub


def check_correlations(n):
    q, M = 1 << n, (1 << n) - 1
    _, exp, log = field(n)
    mul = [[exp[(log[x] + log[y]) % M] if x and y else 0
            for y in range(q)] for x in range(q)]
    chi = []
    for x in range(q):
        t, y = 0, x
        for _ in range(n):
            t ^= y
            y = mul[y][y]
        assert t in (0, 1)
        chi.append(1 - 2 * t)
    assert sum(chi) == 0
    assert all(chi[x ^ y] == chi[x] * chi[y] for x in range(q) for y in range(q))
    units = triples = cubic = 0
    for d in range(1, M + 1):
        if math.gcd(d, M) != 1:
            continue
        units += 1
        F = [0] + [exp[(d * j) % M] for j in log[1:]]
        W = [sum(chi[mul[a][x] ^ F[x]] for x in range(q)) for a in range(q)]
        assert W[0] == 0
        for c in range(q):
            assert sum(W[a] * W[mul[a][c]] for a in range(q)) == q * q * (c == 1)
            for e in range(q):
                T = sum(W[a] * W[mul[a][c]] * W[mul[a][e]] for a in range(q))
                N = (e == 1) + sum((F[c ^ mul[e][t]] ^ F[t]) == 1 for t in range(q))
                assert T == q * q * (N - 1)
                if e == 1:
                    assert T >= 0
                triples += 1
        if max(Counter(F[x] ^ F[x ^ 1] for x in range(q)).values()) <= 2:
            assert sum(w**3 for w in W) == 2 * q * q
            cubic += 1
    return units, triples, cubic


def check_norm():
    twists = exclusions = restricted = 0
    for r in range(3, 21):
        for m in range(1, 13):
            q, M, N = 1 << m, (1 << (r * m)) - 1, (1 << m) - 1
            E = M // N
            assert E == sum(q**i for i in range(r))
            assert E >= r and E % N == r % N and (E * q) % M == E % M
            for s in range(2 * m):
                for sign in (-1, 1):
                    z = sign * (1 << s)
                    d = (E + z - 1) % M + 1
                    d2 = (E + q * z - 1) % M + 1
                    assert d % N == (r + z) % N
                    assert (d2 - q * d) % M == 0
                    twists += 1
                    if r % 2 == 0 and m % 2:
                        assert M % 3 == 0 and d % 3 != 0
                        exclusions += 1
                    if r * m <= 10:
                        _, exp, log = field(r * m)
                        F = [0] + [exp[(d * j) % M] for j in log[1:]]
                        F2 = [0] + [exp[(d2 * j) % M] for j in log[1:]]
                        for i in range(N):
                            assert F[exp[i * E]] == exp[(E * i * (r + z)) % M]
                        for x in range(1, M + 1):
                            assert F2[x] == exp[(log[F[x]] * q) % M]
                        if r % 2 == 0 and m % 2:
                            assert max(Counter(F[x] ^ F[x ^ 1] for x in range(M + 1)).values()) > 2
                        restricted += 1
    return twists, exclusions, restricted


def check_positive(m, r):
    """A single norm class supplies simultaneous witnesses for all c and s."""
    q, n = 1 << m, r * m
    M = (1 << n) - 1
    f, exp, log = field(n)

    def power(x, d):
        return exp[(log[x] * d) % M] if x else int(d == 0)

    def mul(x, y):
        return exp[(log[x] + log[y]) % M] if x and y else 0

    def E(t):
        return (q**t - 1) // (q - 1)

    norm = [power(x, E(r)) for x in range(M + 1)]
    roots = {x for x in range(1, M + 1) if power(x, q - 1) == 1}
    assert len(roots) == q - 1 and set(norm) == roots | {0}
    slices = {b: [] for b in roots}
    for x, b in enumerate(norm):
        if b == norm[x ^ 1]:
            slices[b].append(x)
    assert sum(map(len, slices.values())) == E(r) - 1
    assert all(len(S) % 2 == 0 for S in slices.values())
    b = min(roots, key=lambda z: (-len(slices[z]), z))
    S = slices[b]
    bound = E(r - 1) + E(r - 2) + 2
    assert (bound - 2) * (q - 1) < E(r) - 1 <= len(S) * (q - 1)
    assert len(S) >= bound >= 6
    x = S[0]
    y = next(j for j in S if j not in (x, x ^ 1))
    assert all(norm[t] == b for t in (x, x ^ 1, y, y ^ 1))
    tests = 0
    for c in range(q):
        value = power(b, c)
        for s in range(n):
            d = c * E(r) + (1 << s)
            F = [power(t, d) for t in range(M + 1)]
            representative = (d - 1) % M + 1
            assert all(power(t, representative) == F[t] for t in (x, x ^ 1, y, y ^ 1))
            assert all(F[t] == mul(power(norm[t], c), power(t, 1 << s))
                       for t in (x, x ^ 1, y, y ^ 1))
            assert all(F[t] ^ F[t ^ 1] == value for t in S)
            assert sum(F[t] ^ F[t ^ 1] == value for t in range(M + 1)) >= len(S)
            tests += 1

    def linear(z, t):
        return mul(z, t) ^ mul(power(z, 2) ^ 2, power(t, 2))

    # Select one non-monomial family of affine pieces and include translations.
    F = [linear(z, t) ^ power(z, 3) for t, z in enumerate(norm)]
    assert all(F[t] ^ F[t ^ 1] == linear(b, 1) for t in S)
    for a in range(1, M + 1):
        z = mul(norm[a], b)
        value = linear(z, a)
        for t in (x, y):
            u = mul(a, t)
            assert norm[u] == norm[u ^ a] == z
            assert F[u] ^ F[u ^ a] == value
    return f, tests, b, bound, len(S), x, y, M


def run(live=False):
    yield ("lean", *check_lean(live))
    yield ("digits", *check_digits())
    for n in range(1, 4):
        yield ("cosets", n, *check_cosets(n))
    for n in range(1, 7):
        yield ("signed", n, *check_signed(n))
    for n in range(1, 6):
        yield ("flips", n, *check_flips(n))
    for n in range(1, 9):
        yield ("field", n, *check_field(n))
    for n in range(1, 6):
        yield ("correlations", n, *check_correlations(n))
    yield ("norm", *check_norm())
    for m in range(1, 5):
        for r in range(3, 12 // m + 1):
            yield ("positive", m, r, *check_positive(m, r))


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    flags = parser.add_mutually_exclusive_group()
    flags.add_argument("--live", action="store_true", help="check the built proof objects as well")
    flags.add_argument("--counts", action="store_true", help="write recomputed CSV to stdout")
    args = parser.parse_args()
    stream = io.StringIO()
    csv.writer(stream, lineterminator="\n").writerows(run(args.live))
    result = stream.getvalue()
    if args.counts:
        print(result, end="")
    else:
        assert result == (HERE / "checks.csv").read_text()
        print("Checked declarations, layers, cosets, signed lifts, flips, fields, correlations and norm slices.")
        if args.live:
            print("Live axiom reports match axioms.txt.")


if __name__ == "__main__":
    main()
