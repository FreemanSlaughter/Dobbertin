"""Verify all 65 certificates in the fixed prime-support experiment."""
import json
from pathlib import Path
import certify
import certify_exp
import certify_harmonics
import certify_merged
import inventory

ROOT = Path(__file__).resolve().parent


def main():
    inventory.check()
    verifiers = {'groups': certify.verify, 'phase': certify_exp.verify,
                 'merged': certify_merged.verify,
                 'harmonics': certify_harmonics.verify}
    for kind, name, size in inventory.FILES:
        rows = json.loads((ROOT / name).read_text())
        for row in rows:
            saving = verifiers[kind](row)
            assert saving >= 0
        print(f'Verified {size} strict {kind} comparisons.', flush=True)
    print('All 65 experimental certificates passed.')


if __name__ == '__main__':
    main()
