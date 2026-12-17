#!/usr/bin/env python3
"""Check every file of this repository against the study's freeze record and the release lists.

  python code/tools/verify_release.py            check everything, print a summary
  python code/tools/verify_release.py --list     also print the status of every pinned file
  python code/tools/verify_release.py --data     also require the third-party inputs in data/raw/
                                                 (after python code/tools/fetch_inputs.py)

What it checks.
  1. Every file pinned in FROZEN.md (Stage A, Stage B, the test outputs and the files added after the
     freeze) is present and byte-identical to its frozen digest.
  2. The two exploratory scripts whose digests DECISIONS.md quotes in short form (items 30 and 34)
     still match those digests.
  3. Every third-party input listed in data/raw/MANIFEST.json is either absent (to be fetched) or
     byte-identical to its recorded digest. With --data, absent files are errors.
  4. Every file listed in REDACTIONS.md as edited for the release has the released digest given there.
  5. SHA256SUMS matches every file it lists.
The exit status is 1 if there is any error. The script only reads files.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PIN_ROW = re.compile(r"^\|\s*`([^`]+)`\s*\|\s*`([0-9a-f]{64})`\s*\|\s*$")
EDIT_ROW = re.compile(r"^\|\s*`([^`]+)`\s*\|.*\|\s*`([0-9a-f]{64})`\s*\|\s*`([0-9a-f]{64})`\s*\|\s*$")
# DECISIONS.md items 30 and 34 give these digests with the middle left out.
SHORT_PINS = {"code/explore_laws.py": ("a8cc0443", "b07f"), "code/explore_laws_checks.py": ("a9e87ebc", "dae7")}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def frozen_pins():
    out = {}
    for line in (ROOT / "FROZEN.md").read_text().splitlines():
        m = PIN_ROW.match(line)
        if m:
            out.setdefault(m.group(1), set()).add(m.group(2))
    return out


def edited():
    rows, section = {}, None
    for line in (ROOT / "REDACTIONS.md").read_text().splitlines():
        if line.startswith("## "):
            section = line[3:].lower()
            continue
        if section and section.startswith("files edited"):
            m = EDIT_ROW.match(line)
            if m:
                rows[m.group(1)] = m.group(3)
    return rows


def main():
    need_data = "--data" in sys.argv
    errors, counts, rows = [], {}, []

    def note(status, path):
        counts[status] = counts.get(status, 0) + 1
        rows.append((status, path))
        if status.startswith(("CHANGED", "MISSING")):
            errors.append((status, path))

    pins = frozen_pins()
    for path in sorted(pins):
        p = ROOT / path
        if not p.exists():
            note("MISSING (pinned)", path)
        elif sha(p) in pins[path]:
            note("pinned, match", path)
        else:
            note("CHANGED (pinned)", path)

    for path, (head, tail) in sorted(SHORT_PINS.items()):
        d = sha(ROOT / path) if (ROOT / path).exists() else ""
        note("short digest, match" if d.startswith(head) and d.endswith(tail) else "CHANGED (short digest)", path)

    man = json.loads((ROOT / "data/raw/MANIFEST.json").read_text())
    for source, entry in sorted(man["sources"].items()):
        for f, meta in sorted(entry["files"].items()):
            path = f"data/raw/{source}/{f}"
            p = ROOT / path
            if not p.exists():
                note("MISSING (third-party input)" if need_data else "third-party, to fetch", path)
            elif sha(p) == meta["sha256"]:
                note("third-party, match", path)
            else:
                note("CHANGED (third-party input differs from the manifest)", path)

    for path, digest in sorted(edited().items()):
        p = ROOT / path
        note("edited for release, match" if p.exists() and sha(p) == digest else "CHANGED (edited file)", path)

    n_sums, sums_bad = 0, []
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        d, rel = line.split("  ", 1)
        n_sums += 1
        if not (ROOT / rel).exists() or sha(ROOT / rel) != d:
            sums_bad.append(rel)

    if "--list" in sys.argv:
        for s, path in rows:
            print(f"{s:52s} {path}")
    print(f"files pinned in FROZEN.md: {len(pins)}")
    for s in sorted(counts):
        print(f"  {s:52s} {counts[s]}")
    print(f"SHA256SUMS: {n_sums - len(sums_bad)} of {n_sums} files match")
    for s, path in errors:
        print(f"ERROR {s}: {path}")
    for rel in sums_bad:
        print(f"ERROR SHA256SUMS: {rel}")
    sys.exit(1 if errors or sums_bad else 0)


if __name__ == "__main__":
    main()
