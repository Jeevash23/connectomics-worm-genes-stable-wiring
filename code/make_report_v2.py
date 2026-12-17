"""make_report.py with two more sources. The frozen make_report.py is left as it was at the freeze.

  python3 -I code/make_report_v2.py [--check]

Added sources: simx (results/dev/simulation_extra.json), stagea (results/test/stage_a_primary.json),
posthoc (results/posthoc/settings_check.json), prop (results/posthoc/propensity_sim.json),
recheck (results/recheck/comparison.json), repro (results/reproduction-laptop/comparison.json) and
scale (results/posthoc/scale_table.json) and counts (results/posthoc/propensity_counts.json).

Keys that contain a full stop, such as "both_0.50", are found by trying the longest key first.
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import make_report as m  # noqa: E402

m.FILES.update({"simx": "results/dev/simulation_extra.json", "stagea": "results/test/stage_a_primary.json",
                "posthoc": "results/posthoc/settings_check.json", "prop": "results/posthoc/propensity_sim.json",
                "recheck": "results/recheck/comparison.json", "repro": "results/reproduction-laptop/comparison.json",
                "scale": "results/posthoc/scale_table.json", "counts": "results/posthoc/propensity_counts.json"})


def get(d, path):
    parts = path.split(".")
    i = 0
    while i < len(parts):
        if isinstance(d, list):
            d = d[int(parts[i])]
            i += 1
            continue
        for j in range(len(parts), i, -1):
            k = ".".join(parts[i:j])
            if k in d:
                d, i = d[k], j
                break
        else:
            raise KeyError(path)
    return d


m.get = get

if __name__ == "__main__":
    sys.exit(m.main())
