"""Fill REPORT.template.md from the saved outputs, or check REPORT.md against them.

  python3 -I code/make_report.py          writes REPORT.md
  python3 -I code/make_report.py --check  regenerates and compares, value by value

A placeholder is {{source:path.to.value|format}}, for example {{primary:point.rg_S|.3f}}.
Sources: primary, secondary, dev, sim, selfcheck, frozen.
"""
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(".")
FILES = {
    "primary": "results/test/primary.json",
    "secondary": "results/test/secondary.json",
    "dev": "results/dev/dev_summary.json",
    "sim": "results/dev/simulation.json",
    "selfcheck": "results/dev/selfcheck.json",
    "frozen": "results/dev/frozen_choices.json",
}
PAT = re.compile(r"\{\{(\w+):([^|}]+)(?:\|([^}]+))?\}\}")


def get(d, path):
    for k in path.split("."):
        d = d[int(k)] if isinstance(d, list) else d[k]
    return d


def main():
    src = {k: json.loads((ROOT / v).read_text()) for k, v in FILES.items() if (ROOT / v).exists()}
    tpl = (ROOT / "REPORT.template.md").read_text()
    values = []

    def repl(m):
        v = get(src[m.group(1)], m.group(2))
        fmt = m.group(3)
        if fmt and fmt.endswith("%"):
            s = format(100.0 * v, fmt[:-1])
        else:
            s = format(v, fmt) if fmt else str(v)
        values.append(s)
        return s

    out = PAT.sub(repl, tpl)
    if "--check" in sys.argv:
        cur = (ROOT / "REPORT.md").read_text()
        if cur == out:
            print(f"{len(values)} values checked against the saved outputs, 0 mismatches")
            return 0
        a, b = cur.splitlines(), out.splitlines()
        bad = [i + 1 for i, (x, y) in enumerate(zip(a, b)) if x != y]
        print(f"MISMATCH on {len(bad)} lines, first at line {bad[0] if bad else 'end (length differs)'}")
        return 1
    (ROOT / "REPORT.md").write_text(out)
    print(f"REPORT.md written with {len(values)} values from the saved outputs")
    return 0


if __name__ == "__main__":
    sys.exit(main())
