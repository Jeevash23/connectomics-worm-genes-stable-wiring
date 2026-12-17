#!/usr/bin/env python3
"""Download the third-party inputs listed in data/raw/MANIFEST.json and check each digest.

  python code/tools/fetch_inputs.py                   fetch every file that is missing (about 36 MB, 52 files)
  python code/tools/fetch_inputs.py --only cengen     only the sources whose name contains the word
  python code/tools/fetch_inputs.py --check           fetch nothing, report which files are present and correct
  python code/tools/fetch_inputs.py --from-dir DIR    copy from a local folder laid out like data/raw/ instead
                                                      of downloading (digests are still checked)

Each file comes from the source repository at the commit recorded in the manifest, so the bytes are the
ones the study read. Files go to data/raw/<source>/<path>. A file already present with the right digest
is left alone. A download whose digest differs is not kept, and the script ends with an error listing it.

The study's own code/fetch_data.py fetched the same files on 28 November 2026 and wrote the manifest. It
is pinned by the freeze record and kept as it was. Running it again would rewrite data/raw/MANIFEST.json
with a new time stamp, so this script is the one to use. It never writes the manifest.
The requests carry a generic user agent and nothing else.
"""
import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw"
UA = {"User-Agent": "research-data-script/1.0"}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def arg(name):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else None


def main():
    only, src_dir, check = arg("--only"), arg("--from-dir"), "--check" in sys.argv
    man = json.loads((RAW / "MANIFEST.json").read_text())
    rows = []
    for source, entry in man["sources"].items():
        if only and only not in source:
            continue
        for f, meta in entry["files"].items():
            url = f"https://raw.githubusercontent.com/{entry['repo']}/{entry['commit']}/{f}"
            rows.append((f"{source}/{f}", url, meta["bytes"], meta["sha256"]))
    ok = got = 0
    bad, missing = [], []
    for rel, url, size, digest in rows:
        dest = RAW / rel
        if dest.exists() and sha(dest.read_bytes()) == digest:
            ok += 1
            continue
        if check:
            missing.append(rel)
            continue
        data = None
        if src_dir:
            p = Path(src_dir) / rel
            data = p.read_bytes() if p.exists() else None
        else:
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as resp:
                    data = resp.read(size + 1)
            except OSError as e:
                print("failed", rel, e)
            time.sleep(0.2)
        if data is None:
            missing.append(rel)
            continue
        if len(data) != size or sha(data) != digest:
            bad.append(rel)
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        got += 1
    print(f"{len(rows)} files in the manifest: {ok} already present, {got} {'copied' if src_dir else 'downloaded'}, "
          f"{len(missing)} missing, {len(bad)} with a different digest")
    for p in missing:
        print("missing", p)
    for p in bad:
        print("DIGEST DIFFERS, not kept:", p)
    sys.exit(1 if bad or (missing and not check) else 0)


if __name__ == "__main__":
    main()
