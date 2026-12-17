"""POST HOC. Which class gains more from the true profiles, measure by measure.

Collects numbers that are already in the saved outputs and says which of the two is larger.
Nothing is fitted. Writes results/posthoc/scale_table.json.

  python3 -I code/posthoc_scale_table.py
"""
import json
import pathlib

ROOT = pathlib.Path(".")
prim = json.loads((ROOT / "results/test/primary.json").read_text())
sec = json.loads((ROOT / "results/test/secondary.json").read_text())
sta = json.loads((ROOT / "results/test/stage_a_primary.json").read_text())
two = prim["pairs_of_two_test_types"]
wm = sec["without_matching"]["point"]
rows = {
    "primary_relative": ("prospective, the planned measure", prim["point"]["rg_S"], prim["point"]["rg_V"]),
    "primary_plain": ("prospective, reported beside it", prim["point"]["gain_S"], prim["point"]["gain_V"]),
    "two_test_types_relative": ("prospective, reported beside it", two["rg_S"], two["rg_V"]),
    "two_test_types_plain": ("prospective, reported beside it", two["gain_S"], two["gain_V"]),
    "without_matching_relative": ("secondary", wm["rg_S"], wm["rg_V"]),
    "without_matching_plain": ("secondary", wm["gain_S"], wm["gain_V"]),
    "stage_a_plain": ("the design as first frozen", sta["point"]["delta_S"], sta["point"]["delta_V"]),
}
out = {"label": "POST HOC collection of saved numbers. Nothing is fitted here",
       "rows": {k: {"kind": kind, "stable": s, "variable": v, "larger": "stable" if s > v else "variable"}
                for k, (kind, s, v) in rows.items()}}
out["n_rows"] = len(rows)
out["n_stable_larger"] = sum(r["larger"] == "stable" for r in out["rows"].values())
out["n_relative_rows"] = sum(k.endswith("relative") for k in rows)
out["n_relative_rows_stable_larger"] = sum(r["larger"] == "stable" for k, r in out["rows"].items() if k.endswith("relative"))
out["n_plain_rows"] = sum(k.endswith("plain") for k in rows)
out["n_plain_rows_stable_larger"] = sum(r["larger"] == "stable" for k, r in out["rows"].items() if k.endswith("plain"))
(ROOT / "results/posthoc/scale_table.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
