#!/usr/bin/env python3
"""
Frontier diagnostic runner for the Dobbertin Conjecture project.
Compiles fast_lab.cpp into local build/, analyzes Freeman Slaughter's Report III
unit censuses (n = 7..23), runs all-exponent (unit + non-unit) rank scans for
5 <= n <= 16, runs complete weight-4 APN censuses for 4 <= n <= 30 (cross-checking
every survivor against templates/standard.py), and probes l=2 half-Frobenius templates.
"""

import csv
import math
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent
REPO_ROOT = CODE_DIR.parents[2]
BUILD_DIR = CODE_DIR / "build"
FAST_LAB_SRC = CODE_DIR / "fast_lab.cpp"
FAST_LAB_BIN = BUILD_DIR / "fast_lab"
OUT_FILE = CODE_DIR / "frontier_results.txt"

sys.path.insert(0, str(REPO_ROOT / "templates"))
import standard as std_mod  # noqa: E402


def compile_fast_lab() -> None:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    cmd = [
        "g++",
        "-O3",
        "-std=c++20",
        "-march=native",
        str(FAST_LAB_SRC),
        "-o",
        str(FAST_LAB_BIN),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Compilation failed:\n{res.stderr}")


def is_single_run_or_inv(n: int, d: int) -> int | None:
    M = (1 << n) - 1
    d_mod = d % M
    for t in range(1, n):
        r = (1 << t) - 1
        for s in range(n):
            if (r << s) % M == d_mod:
                return t
        if math.gcd(r, M) == 1:
            ri = pow(r, -1, M)
            for s in range(n):
                if (ri << s) % M == d_mod:
                    return -t
    return None


def analyze_report_iii_censuses() -> str:
    lines = ["=== REPORT_III_PRIME_UNIT_CENSUSES (n = 7, 11, 13, 17, 19, 23) ==="]
    poisson_const = (1.0 - math.exp(-1.0)) / 2.0
    lines.append(
        f"Reference constants: APN = 0.500000q | single-run peak c3 = 71/168 = {71/168:.6f}q | "
        f"Poisson(1/2) odd-fiber density (1 - e^-1)/2 = {poisson_const:.6f}q"
    )
    for fn in [
        REPO_ROOT / "report-III" / "rank" / "ranks.csv",
        REPO_ROOT / "report-III" / "rank" / "ranks23.csv",
    ]:
        by_n: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
        with fn.open() as f:
            for row in csv.reader(f):
                if not row or not row[0].isdigit():
                    continue
                by_n[int(row[0])].append((int(row[3]), int(row[1]), int(row[2])))
        for n in sorted(by_n):
            q = 1 << n
            rows = sorted(by_n[n], reverse=True)
            apn_cnt = 0
            max_run = 0
            non_run = []
            for rk, d, dinv in rows:
                if rk == q // 2:
                    apn_cnt += 1
                    continue
                if is_single_run_or_inv(n, d) is not None:
                    if rk > max_run:
                        max_run = rk
                else:
                    non_run.append((rk, d, dinv))
            top_nonrun_rk = non_run[0][0] if non_run else 0
            gap = (max_run - top_nonrun_rk) / q
            excess_poisson = top_nonrun_rk / q - poisson_const
            lines.append(
                f"n={n:2d}: unit_classes={len(rows):6d} APN={apn_cnt:2d} "
                f"max_run={max_run:7d} ({max_run/q:.6f}q) "
                f"max_nonrun={top_nonrun_rk:7d} ({top_nonrun_rk/q:.6f}q) "
                f"gap={gap:.6f}q excess_over_Poisson={excess_poisson:+.6f}q"
            )
            for rk, d, dinv in non_run[:3]:
                lines.append(
                    f"   top_nonrun: rk={rk} ({rk/q:.6f}q) d={d} ({bin(d)[2:]}) dinv={dinv} ({bin(dinv)[2:]})"
                )
    return "\n".join(lines)


def classify_exponent_in_dim(n: int, d: int) -> dict:
    # Use Freeman's standard.py exact classifier for ell=1, P=[d], Q=[1] at dimension n
    return std_mod.Template(1, [d], [1]).dimension(n, check=False, show_d=False)


def report_half_frobenius_number_field() -> str:
    cases = [
        ("1 + T (Gold)", 1, 1),
        ("3 - T (Kasami)", 3, -1),
        ("1 + 3T (Welch)", 1, 3),
        ("3 + T (m=3 mod 4)", 3, 1),
        ("5 + T (m=1 mod 4)", 5, 1),
        ("7 + T (m=3 mod 4)", 7, 1),
        ("9 + T (m=1 mod 4)", 9, 1),
        ("11 + T (m=3 mod 4)", 11, 1),
        ("13 + T (m=1 mod 4)", 13, 1),
        ("15 + T (m=3 mod 4)", 15, 1),
        ("1 + 5T", 1, 5),
        ("1 + 7T", 1, 7),
        ("1 + 9T", 1, 9),
        ("1 + 11T", 1, 11),
        ("1 - 3T", 1, -3),
        ("5 - T", 5, -1),
        ("7 - T", 7, -1),
        ("3 + 5T", 3, 5),
    ]
    lines = ["=== HALF_FROBENIUS_NUMBER_FIELD_TEST (templates/standard.py, ell=2) ==="]
    for label, a, b in cases:
        rep = std_mod.Template(2, [a, b], [1]).report()
        lines.append(
            f"{label:22s}: j={rep['j']} eventually_standard={rep['eventually_standard_at_primes']} "
            f"matches={rep['matches']}"
        )
    return "\n".join(lines)


def run_fast_lab(args: list[str]) -> str:
    res = subprocess.run([str(FAST_LAB_BIN), *args], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"fast_lab {' '.join(args)} failed:\n{res.stderr}")
    return res.stdout.strip()


def annotate_weight4_output(raw_out: str) -> tuple[str, list[tuple[int, int, str]]]:
    annotated = []
    nonstandard_survivors: list[tuple[int, int, str]] = []
    pat = re.compile(r"d=(\d+)\s+(\{[^}]+\})")
    for line in raw_out.splitlines():
        if not line.startswith("n="):
            annotated.append(line)
            continue
        m_n = re.match(r"n=\s*(\d+)", line)
        assert m_n is not None
        n = int(m_n.group(1))
        matches = pat.findall(line)
        extra = []
        for d_str, supp_str in matches:
            d = int(d_str)
            cls = classify_exponent_in_dim(n, d)
            status = cls["status"]
            if status == "standard":
                w = cls["witness"]
                fam = w["family"]
                tgt = w["target"]
                k_info = f",k={w['k']}" if "k" in w else ""
                extra.append(f"{supp_str}:d={d}->STANDARD({fam},{tgt}{k_info})")
            else:
                extra.append(f"{supp_str}:d={d}->NONSTANDARD({status})")
                nonstandard_survivors.append((n, d, supp_str))
        if extra:
            annotated.append(line + "  ==> " + "; ".join(extra))
        else:
            annotated.append(line)
    return "\n".join(annotated), nonstandard_survivors


def main() -> None:
    compile_fast_lab()
    sections = []

    sections.append(analyze_report_iii_censuses())

    all_ranks_out = run_fast_lab(["all_ranks", "5", "16"])
    sections.append("\n".join(row.rstrip() for row in all_ranks_out.splitlines()))

    w4_raw = run_fast_lab(["weight4", "4", "30"])
    w4_annotated, nonstandard_w4 = annotate_weight4_output(w4_raw)
    sections.append(w4_annotated)
    if nonstandard_w4:
        sections.append(f"ALERT: NONSTANDARD WEIGHT-4 SURVIVORS FOUND: {nonstandard_w4}")
    else:
        sections.append("VERIFIED: 0 non-standard weight-4 APN survivors in 4 <= n <= 30.")

    sections.append(report_half_frobenius_number_field())

    hf_out = run_fast_lab(["half_frobenius"])
    sections.append(hf_out)

    full_text = "\n\n".join(sections) + "\n"
    OUT_FILE.write_text(full_text)
    print(full_text)
    if nonstandard_w4:
        sys.exit(2)


if __name__ == "__main__":
    main()
