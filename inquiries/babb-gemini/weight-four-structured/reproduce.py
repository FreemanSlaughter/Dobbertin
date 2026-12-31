"""Optional deterministic replay of the product search from the dimension sieve."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

from jobs import jobs


def solve(task):
    _, n, t, *rest = task
    line = " ".join(map(str, (n, t, *rest))) + "\n"
    proc = subprocess.run(["build/search"], input=line, text=True, capture_output=True, check=True)
    assert proc.stdout.startswith(f"{n},{t},") and proc.stdout.count("\n") == 1
    return n, t, proc.stdout


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    with ThreadPoolExecutor(max_workers=parser.parse_args().jobs) as pool:
        rows = sorted(pool.map(solve, sorted(jobs(), reverse=True)))
    result = "n,t,tail,x,y\n" + "".join(row for n,t,row in rows)
    Path("build/regenerated.csv").write_text(result)
    if result != Path("product.csv").read_text():
        raise SystemExit("Different certificates")
    print(f"Reproduced all {len(rows)} rows byte for byte.")
