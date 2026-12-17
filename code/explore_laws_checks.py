"""EXPLORATORY checks, written on 29 November 2026 at about 12:50, after the first look had been read.

The first look (code/explore_laws.py) found that in young animals the left and right copies of a
connection, and the two youngest animals, are more alike than chance allows, and that this fades with
age. Before that is taken as a clue, four dull explanations are checked. The checks and how each is
read were written here before the script was first run. Nothing here is a test.

The measure everywhere is the dispersion of the first look. A connection's synapses are split
between two copies. 1 means the split is as uneven as pure chance at a shared rate makes it. Below 1
means the copies are more alike than chance. Couples with at least two synapses in total.

R1. Shared synapses. One synapse site can have several postsynaptic partners. When the two copies
    share their presynaptic cell (an unpaired cell onto a left and a right partner), one site can
    count for both copies and make them look alike. The left-right dispersion is recomputed (a) for
    all couples, which must reproduce the first look, (b) without couples that share the presynaptic
    cell, (c) without couples that share any cell.
    Reading. If the young animals move to about 1 in (b) or (c), the clue was this artefact.

R2. Room. A small contact may hold one or two synapses only, so counts cannot scatter. Inside each
    animal that has contact areas, couples are split into three equal groups by synapse density
    (the couple's synapses over its contact area) and, separately, by contact area.
    Reading. If the young animals are tight only in the densest third, or only in the smallest
    contacts, room explains the clue. If they are tight in every third, it does not.

R3. Between animals at every age. The first look compared only the two youngest and the two adults.
    Here every pair of the eight animals is compared (28 pairs), so nothing is picked. The same is
    not possible within one animal for annotators who can see both sides, so this leg does not
    depend on what annotators saw inside one image stack.
    Reading. Animals of unequal age differ by growth as well, which can only raise the number. If
    pairs of young animals are well below 1 and pairs that include an adult are not, the clue holds
    between animals too.

R4. Double rows. Rows of the synapse list that repeat the same site and the same two cells.
    Reading. Repeats would raise the dispersion, not lower it. Reported for completeness.

  python -I code/explore_laws_checks.py

Writes results/posthoc/laws_checks.json. Reads raw tables and results/posthoc/laws_first_look.json.
"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import explore_laws as L  # noqa: E402

ROOT = L.ROOT
N_BOOT = 300
GROUPS = {"young (animals 1 to 3)": ["Dataset1", "Dataset2", "Dataset3"],
          "middle (animals 4 to 6)": ["Dataset4", "Dataset5", "Dataset6"],
          "adults (animals 7 and 8)": ["Dataset7", "Dataset8"]}


def dispersion(x, n, p, cluster, rng):
    """Dispersion for couples with n >= 2, with a bootstrap interval over clusters."""
    x, n, p, cluster = np.asarray(x, float), np.asarray(n, float), np.asarray(p, float), np.asarray(cluster)
    keep = n >= 2
    x, n, p, cluster = x[keep], n[keep], p[keep], cluster[keep]
    if len(x) < 10:
        return {"n_couples": int(len(x))}
    num, den = (x - n * p) ** 2, n * p * (1 - p)
    ids, inv = np.unique(cluster, return_inverse=True)
    cn, cd = np.bincount(inv, num), np.bincount(inv, den)
    boots = []
    for _ in range(N_BOOT):
        pick = rng.integers(0, len(ids), len(ids))
        boots.append(cn[pick].sum() / cd[pick].sum())
    return {"n_couples": int(len(x)), "dispersion": float(num.sum() / den.sum()),
            "interval": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
            "one_copy_empty_observed": float(((x == 0) | (x == n)).mean()),
            "one_copy_empty_expected": float((p ** n + (1 - p) ** n).mean())}


def couples(d, counts, contact, info):
    """Left-right couples of one animal, enumerated as in the first look."""
    c = counts[d]
    cells = sorted(set(c.index) | set(c.columns) | (set(contact[d].index) if d in contact else set()))
    cells = [k for k in cells if k in info]
    cset = set(cells)
    get = lambda i, j: float(c.at[i, j]) if (i in c.index and j in c.columns) else 0.0  # noqa: E731
    m = contact.get(d)
    area = lambda i, j: float(m.at[i, j]) if (m is not None and i in m.index and j in m.columns) else np.nan  # noqa: E731
    rows = []
    for i in cells:
        mi = L.mirror(i, info)
        for j in cells:
            if i == j:
                continue
            mj = L.mirror(j, info)
            left_first = (mi != i and i.endswith("L")) or (mi == i and mj != j and j.endswith("L"))
            if not left_first or mi not in cset or mj not in cset or mi == mj:
                continue
            x, y = get(i, j), get(mi, mj)
            if x + y < 1:
                continue
            rows.append({"dataset": d, "x": x, "n": x + y, "cls": info[i]["class"], "shared_pre": mi == i,
                         "shared_post": mj == j, "a1": area(i, j), "a2": area(mi, mj)})
    t = pd.DataFrame(rows)
    t["p"] = t["x"].sum() / t["n"].sum()
    return t


def thirds(v):
    r = v.rank(method="first")
    return np.minimum((3 * (r - 1) / len(v)).astype(int), 2)


def main():
    rng = np.random.default_rng(2026112902)
    neurons, contact, syn, info = L.load_cells()
    syn = syn[syn["pre"].isin(info) & syn["post"].isin(info) & (syn["pre"] != syn["post"])]
    counts = {d: syn[syn["dataset"] == d].groupby(["pre", "post"]).size().unstack(fill_value=0) for d in L.DATASETS}
    first = json.loads((ROOT / "results/posthoc/laws_first_look.json").read_text())
    out = {"label": "EXPLORATORY checks of dull explanations, after the first look had been read. Not a test. Checks fixed in the script before its first run"}
    cp = {d: couples(d, counts, contact, info) for d in L.DATASETS}

    # R1
    r1 = {}
    for d, t in cp.items():
        full = dispersion(t["x"], t["n"], t["p"], t["cls"], rng)
        want = first["E2_left_right"][d]["equal_share"]["dispersion"]
        assert abs(full["dispersion"] - want) < 1e-9, f"{d}: does not reproduce the first look"
        a = t[~t["shared_pre"]]
        b = t[~t["shared_pre"] & ~t["shared_post"]]
        r1[d] = {"all_couples": full,
                 "share_of_couples_with_shared_presynaptic_cell": float(t.loc[t["n"] >= 2, "shared_pre"].mean()),
                 "without_shared_presynaptic_cell": dispersion(a["x"], a["n"], a["p"], a["cls"], rng),
                 "without_any_shared_cell": dispersion(b["x"], b["n"], b["p"], b["cls"], rng)}
    for g, ds in GROUPS.items():
        t = pd.concat([cp[d] for d in ds])
        b = t[~t["shared_pre"] & ~t["shared_post"]]
        r1[g] = {"all_couples": dispersion(t["x"], t["n"], t["p"], t["cls"], rng),
                 "without_any_shared_cell": dispersion(b["x"], b["n"], b["p"], b["cls"], rng)}
    out["R1_shared_synapses"] = r1
    print("R1 done", flush=True)

    # R2
    r2 = {"by_animal": {}, "by_age_group": {}}
    tagged = []
    for d in L.WITH_CONTACT:
        t = cp[d]
        t = t[(t["n"] >= 2) & (t["a1"] > 0) & (t["a2"] > 0)].copy()
        t["density_third"] = thirds(t["n"] / (t["a1"] + t["a2"]))
        t["area_third"] = thirds(t["a1"] + t["a2"])
        tagged.append(t)
        r2["by_animal"][d] = {
            "by_density": {str(k + 1): {**dispersion(s["x"], s["n"], s["p"], s["cls"], rng), "mean_n": float(s["n"].mean())}
                           for k, s in t.groupby("density_third")},
            "by_area": {str(k + 1): {**dispersion(s["x"], s["n"], s["p"], s["cls"], rng), "mean_n": float(s["n"].mean())}
                        for k, s in t.groupby("area_third")}}
    allc = pd.concat(tagged)
    for g, ds in GROUPS.items():
        t = allc[allc["dataset"].isin(ds)]
        r2["by_age_group"][g] = {
            "animals_with_contact": sorted(t["dataset"].unique().tolist()),
            "by_density": {str(k + 1): {**dispersion(s["x"], s["n"], s["p"], s["cls"], rng), "mean_n": float(s["n"].mean())}
                           for k, s in t.groupby("density_third")},
            "by_area": {str(k + 1): {**dispersion(s["x"], s["n"], s["p"], s["cls"], rng), "mean_n": float(s["n"].mean())}
                        for k, s in t.groupby("area_third")}}
    out["R2_room"] = r2
    print("R2 done", flush=True)

    # R3
    present = [set(contact[d].index) for d in L.WITH_CONTACT] + [set(counts["Dataset7"].index) | set(counts["Dataset7"].columns)]
    common = sorted(c for c in info if info[c]["embryonic"] and all(c in s for s in present))
    tab = L.stack(counts, {c: c for c in common})
    cl = np.array([info[i]["class"] for i in tab.index.get_level_values(0)])
    r3 = {"n_common_cells": len(common), "pairs": {}, "matrix": [[None] * 8 for _ in range(8)]}
    for a in range(8):
        for b in range(a + 1, 8):
            x, y = tab[a].values.astype(float), tab[b].values.astype(float)
            n = x + y
            p = np.full(len(x), x.sum() / n.sum())
            res = dispersion(x, n, p, cl, rng)
            res["first_animal_share"] = float(p[0])
            r3["pairs"][f"{a + 1}-{b + 1}"] = res
            r3["matrix"][a][b] = r3["matrix"][b][a] = res["dispersion"]
    assert abs(r3["pairs"]["7-8"]["dispersion"] - first["E3_between_animals"]["cells"]["adults_7_and_8"]["dispersion"]) < 1e-9
    assert abs(r3["pairs"]["1-2"]["dispersion"] - first["E3_between_animals"]["cells"]["youngest_1_and_2"]["dispersion"]) < 1e-9
    out["R3_between_animals"] = r3

    # R4
    raw = pd.read_csv(L.W / "tables/synapse_list.csv", usecols=["dataset", "pre", "post", "syn_id"])
    raw = raw[raw["pre"].isin(info) & raw["post"].isin(info) & (raw["pre"] != raw["post"])]
    dup = raw.duplicated(["dataset", "syn_id", "pre", "post"])
    sites = raw.groupby(["dataset", "syn_id"]).size()
    out["R4_double_rows"] = {"rows": int(len(raw)), "repeated_rows": int(dup.sum()),
                             "repeated_rows_per_animal": {d: int(dup[raw["dataset"] == d].sum()) for d in L.DATASETS},
                             "mean_partners_per_site": {d: float(sites[d].mean()) for d in L.DATASETS}}

    dest = ROOT / "results/posthoc/laws_checks.json"
    dest.write_text(json.dumps(out, indent=1))
    print("wrote", dest)

    def f(r):
        return "n/a" if "dispersion" not in r else f"{r['dispersion']:.2f} [{r['interval'][0]:.2f},{r['interval'][1]:.2f}] ({r['n_couples']})"
    print("\nR1 left-right: all | no shared pre | no shared cell | share with shared pre")
    for d in L.DATASETS:
        v = r1[d]
        print(f"  {d}: {f(v['all_couples'])} | {f(v['without_shared_presynaptic_cell'])} | {f(v['without_any_shared_cell'])} | {v['share_of_couples_with_shared_presynaptic_cell']:.2f}")
    for g in GROUPS:
        print(f"  {g}: {f(r1[g]['all_couples'])} | no shared cell {f(r1[g]['without_any_shared_cell'])}")
    print("\nR2 by age group, thirds from low to high (dispersion, mean n)")
    for g, v in r2["by_age_group"].items():
        for key in ("by_density", "by_area"):
            print(f"  {g} {key}: " + " | ".join(f"{f(s)} n~{s['mean_n']:.1f}" for s in v[key].values()))
    print("\nR3 between animals, dispersion matrix")
    for a in range(8):
        print("  " + " ".join("  .  " if v is None else f"{v:5.2f}" for v in r3["matrix"][a]))
    print("\nR4", json.dumps(out["R4_double_rows"]))


if __name__ == "__main__":
    main()
