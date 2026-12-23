"""Compare the results of another csaw version with the fixtures, without tolerance.

Usage: Rscript --vanilla reference/bam/generate.R OTHER.json
       python reference/bam/compare_versions.py OTHER.json REPORT.json

The exit status is 1 if any call differs.
"""

import hashlib
import json
import sys
from pathlib import Path

FIXTURES = Path(__file__).with_name("expected.json")


def settings(case):
    return {
        k: case[k]
        for k in ("files", "file", "param", "windows", "regions")
        if k in case
    }


def main():
    other_path, report = map(Path, sys.argv[1:])
    fixtures, other = (json.loads(p.read_text()) for p in (FIXTURES, other_path))
    assert fixtures["regions"] == other["regions"]
    summary = {
        "R": other["R"],
        "packages": other["packages"],
        "fixtures": fixtures["packages"],
        "sha256": {
            "expected.json": hashlib.sha256(FIXTURES.read_bytes()).hexdigest(),
            "other results": hashlib.sha256(other_path.read_bytes()).hexdigest(),
        },
    }
    passed = True
    for kind in ("cases", "sizes"):
        pairs = list(zip(fixtures[kind], other[kind], strict=True))
        different = [settings(ours) for ours, theirs in pairs if ours != theirs]
        summary[kind] = {"calls": len(pairs), "different": different}
        passed &= not different
    report.write_text(json.dumps(summary, indent=2) + "\n", newline="\n")
    print("PASS" if passed else "FAIL")
    return not passed


if __name__ == "__main__":
    sys.exit(main())
