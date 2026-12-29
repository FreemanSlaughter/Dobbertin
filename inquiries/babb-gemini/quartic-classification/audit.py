"""Check the immutable companion proofs and optionally rerun their verifiers."""

import argparse
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

HERE = Path(__file__).resolve().parent


def manifest(file):
    seen = set()
    for line in file.read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert name not in seen and Path(name).name == name and name not in (".", "..")
        seen.add(name)
        yield digest, name


def check(file, digest):
    if sha256(file.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Checksum mismatch for {file}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify", action="store_true", help="Run each pinned Python verifier"
    )
    args = parser.parse_args()
    packages = []
    files = 0
    for digest, name in manifest(HERE / "packages.sha256"):
        folder = HERE.parent / name
        sums = folder / "SHA256SUMS"
        check(sums, digest)
        entries = {path: h for h, path in manifest(sums)}
        assert "verify.py" in entries and "README.md" in entries
        for filename, expected in entries.items():
            check(folder / filename, expected)
        files += len(entries)
        packages.append(folder)
    assert len(packages) == 25
    print(
        f"Verified {len(packages)} companion manifests and {files} files.", flush=True
    )
    if args.verify:
        for folder in packages:
            print(f"=== {folder.name} ===", flush=True)
            subprocess.run([sys.executable, "-B", "verify.py"], cwd=folder, check=True)
        print(f"All {len(packages)} companion verifiers passed.")


if __name__ == "__main__":
    main()
