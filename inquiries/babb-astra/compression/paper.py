"""Typeset the mathematical notes with Pandoc and pdfLaTeX."""
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"
BUILD.mkdir(exist_ok=True)
for topic in ("README", "descent", "sharp", "approximation"):
    s = (ROOT / (topic+".md")).read_text()
    s = s.split("## Reproduction")[0].split("## Status of the inputs")[0]
    s = re.sub(r"\[([^\]]+)\]\([a-zA-Z0-9_-]*[./][a-zA-Z0-9./_-]*\)", r"\1", s)
    s = re.sub(r"^## \d+\. ", "## ", s, flags=re.M)
    if topic == "README":
        s = s[s.index("**Proposed consequence"):]
        s = "# Short coprime multipliers for four points on a circle\n\n" + s
    if topic == "approximation":
        s = s.split("Run the checker")[0]
    subprocess.run(["pandoc", "-f", "markdown", "-t", "latex", "--no-highlight",
                    "--columns=115", "-o", str(BUILD / (topic+".tex"))],
                   text=True, input=s, check=True)
for _ in range(2):
    subprocess.run(["pdflatex", "-halt-on-error", "-interaction=nonstopmode",
                    "-output-directory=build", "weight-four.tex"], cwd=ROOT, check=True)
(ROOT / "weight-four.pdf").write_bytes((BUILD / "weight-four.pdf").read_bytes())
