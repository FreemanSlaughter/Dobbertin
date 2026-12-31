"""Build the review PDF from the same proof notes and the verified CSVs."""
from collections import defaultdict
from pathlib import Path
import os
import csv
import re
import subprocess

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"


def read(name):
    with (ROOT / name).open() as f:
        return list(csv.DictReader(f))


def main():
    BUILD.mkdir(exist_ok=True)
    cases = read("coverage.csv")
    unresolved = read("remaining.csv")
    direct = read("short/witnesses.csv") + read("orbits/witnesses.csv") + read("followup/gemini.csv") + read("followup/algebra.csv") + read("campaign/witnesses.csv")
    lengths = defaultdict(list)
    for row in unresolved:
        lengths[row["n"]].append(row["t"])
    with (BUILD / "tables.tex").open("w") as out:
        print(r"\newcommand{\numDirect}{" + str(len(direct)) + "}", file=out)
        print(r"\newcommand{\numFound}{" + str(len(cases)-len(unresolved)) + "}", file=out)
        print(r"\newcommand{\numLeft}{" + str(len(unresolved)) + "}", file=out)
        print(r"\newcommand{\openRows}{%", file=out)
        for n, ts in lengths.items():
            print(n, "&", len(ts), "&", ", ".join(ts), r"\\", file=out)
        print("}", file=out)
        print(r"\newcommand{\witnessRows}{%", file=out)
        for row in sorted(direct, key=lambda r: (int(r["n"]), int(r["t"]))):
            print(" & ".join(row[field] for field in ("n", "t", "tail", "x", "y")), r"\\", file=out)
        print("}", file=out)
    for topic in ("geometry", "newton", "cutoff", "parity", "short", "orbits", "followup", "campaign"):
        names = {"geometry": "geometry/flags.md", "cutoff": "geometry/cutoff.md"}
        path = ROOT / names.get(topic, topic + "/README.md")
        note = path.read_text()
        note = re.split(r"^## (?:Optional regeneration|Reproduction)$", note, flags=re.M)[0]
        # Keep external citations. File references are relative to each note.
        note = re.sub(r"\[([^\]]+)\]\([a-zA-Z0-9_-]*[./][a-zA-Z0-9./_-]*\)", r"\1", note)
        note = re.sub(r"^## \d+\. ", "## ", note, flags=re.M)
        note = note.replace("ℓ", r"$\ell$")
        subprocess.run(["pandoc", "-f", "markdown", "-t", "latex", "--no-highlight",
                        "--columns=120", "-o", str(BUILD / (topic + ".tex"))],
                       text=True, input=note, check=True)
    os.environ.update(SOURCE_DATE_EPOCH="1704067200", FORCE_SOURCE_DATE="1")
    for _ in range(2):
        subprocess.run(["pdflatex", "-halt-on-error", "-interaction=nonstopmode",
                        "-output-directory=build", "progressions.tex"], cwd=ROOT, check=True)
    (ROOT / "progressions.pdf").write_bytes((BUILD / "progressions.pdf").read_bytes())


if __name__ == "__main__":
    main()
