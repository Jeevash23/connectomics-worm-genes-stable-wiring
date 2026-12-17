#!/usr/bin/env python3
"""Compare a verdict file from a new run of the test with the published one, value by value.

  python code/tools/compare_primary.py NEW_primary.json [PUBLISHED_primary.json]

The published file defaults to results/test/primary.json. The run record (machine, versions, time) and
the run time in seconds are left out of the comparison, because they differ by design. Every other
number and every verdict is compared. Numbers count as equal when they differ by at most 1e-9.
The exit status is 1 if any value differs.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SKIP = {"record", "seconds"}


def leaves(d, prefix=""):
    if isinstance(d, dict):
        for k, v in d.items():
            if k not in SKIP:
                yield from leaves(v, f"{prefix}{k}.")
    elif isinstance(d, list):
        for i, v in enumerate(d):
            yield from leaves(v, f"{prefix}{i}.")
    else:
        yield prefix[:-1], d


def main():
    new = json.loads(Path(sys.argv[1]).read_text())
    pub = json.loads(Path(sys.argv[2] if len(sys.argv) > 2 else ROOT / "results/test/primary.json").read_text())
    a, b = dict(leaves(pub)), dict(leaves(new))
    diffs = []
    for k in sorted(set(a) | set(b)):
        x, y = a.get(k), b.get(k)
        if isinstance(x, (int, float)) and isinstance(y, (int, float)) and not isinstance(x, bool):
            if abs(x - y) > 1e-9:
                diffs.append((k, x, y))
        elif x != y:
            diffs.append((k, x, y))
    print(f"{len(a)} values in the published file, {len(diffs)} differ")
    for k, x, y in diffs[:50]:
        print(f"  {k}: published {x!r}, new {y!r}")
    sys.exit(1 if diffs else 0)


if __name__ == "__main__":
    main()
