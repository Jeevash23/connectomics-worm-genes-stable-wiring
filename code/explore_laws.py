"""EXPLORATORY first look. Written on 29 November 2026 at about 12:20, after the test of C4 had been read.

Nothing here is a test and nothing here can change a verdict of C4. The owner asked whether a simple
law hides behind the result (contact, genes, age and chance). To keep the look honest, the questions
and the statistics below were written down before the script was first run, and they are not to be
changed afterwards. New questions go into a new script.

Material. The eight nerve rings of Witvliet et al. 2021, at the level of single cells. Neurons only
(sensory, inter, motor, modulatory). A "count" is the number of synapse sites from one cell to another
in one animal. No gene data are used in this script.

E1. The contact law. In each animal that has contact areas (seven of the eight), over ordered pairs of
    cells that touch:
      count ~ Poisson, log mean = a + b * log(area)          (b = 1 would mean count is proportional to area)
      present ~ Bernoulli, log odds = a + b * log(area)
    Is a straight line in log(area) enough? A model with an added squared term is compared with the
    straight line on held-out presynaptic cells (five folds). Reported: b with a bootstrap interval over
    presynaptic cells, the held-out gain of the curve over the line, and a table in ten bins of area.

E2. The chance law inside one animal. Left and right copies of the same connection (for example
    ADAL to AVAR and ADAR to AVAL) share genes, age and animal. If each copy drew its count by chance
    at one shared rate, then given the total n of the two copies, the left count is Binomial(n, p).
    Reported for couples with n of at least 2: the dispersion (1 means pure chance), the excess
    correlation rho (0 means pure chance, above 0 means the two copies really differ, below 0 means
    counts are held more equal than chance would), and how often one copy is empty against the
    Binomial expectation. Also with p set from the two copies' contact areas.

E3. The chance law between animals.
    (a) The two adults (Datasets 7 and 8) as two copies of each connection, same statistics as E2.
        The two youngest (Datasets 1 and 2, five hours apart) as a second pair.
    (b) All eight animals with one growth factor per animal. Given a pair's total T over the eight
        animals, its counts would be Multinomial(T, share of each animal). Reported: dispersion, rho,
        and the number of animals in which the connection is present, observed against expected.
        Done for cells and for the 74 neuron types of C4. A rho above 0 here can also come from
        connections that grow at different speeds, so (a) and E2 are the cleaner readings.

Controls on simulated counts. The same statistics on counts drawn from the chance law itself (rho
should come back as 0) and on counts with a planted rho of 0.1 (it should come back as 0.1).

  python -I code/explore_laws.py

Writes results/posthoc/laws_first_look.json. Reads raw tables only. Writes nowhere else.
"""
import hashlib
import json
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
W = ROOT / "data/raw/witvliet-nature2021"
DATASETS = ["Dataset%d" % i for i in range(1, 9)]
WITH_CONTACT = [d for d in DATASETS if d != "Dataset7"]
NEURON_KINDS = {"sensory", "inter", "motor", "modulatory"}
SUFFIXES = {"", "L", "R", "D", "V", "DL", "DR", "VL", "VR"}
N_BINS = [(2, 2), (3, 4), (5, 8), (9, 16), (17, 10 ** 9)]
N_BOOT = 300
N_SIM = 300


# ---------- cells ----------

def cell_class(cell, classes):
    best = None
    for c in classes:
        if cell.startswith(c) and cell[len(c):] in SUFFIXES and (best is None or len(c) > len(best)):
            best = c
    return best


def load_cells():
    neurons = pd.read_csv(W / "tables/_neurons.csv").set_index("class")
    contact = {d: pd.read_csv(W / f"data/physical_contact/{d}_adjacency.csv", index_col=0).fillna(0.0) for d in WITH_CONTACT}
    syn = pd.read_csv(W / "tables/synapse_list.csv", usecols=["dataset", "pre", "post"])
    names = set(syn["pre"]) | set(syn["post"])
    for m in contact.values():
        names |= set(m.index)
    info = {}
    for cell in sorted(names):
        c = cell_class(cell, neurons.index)
        if c is not None and neurons.loc[c, "type"] in NEURON_KINDS:
            info[cell] = {"class": c, "embryonic": neurons.loc[c, "integration"] == "embryonic"}
    return neurons, contact, syn, info


def mirror(cell, info):
    for a, b in (("L", "R"), ("R", "L")):
        if cell.endswith(a):
            other = cell[:-1] + b
            if other in info and info[other]["class"] == info[cell]["class"]:
                return other
    return cell


# ---------- small GLMs ----------

def _loglik(eta, y, family):
    if family == "poisson":
        return float((y * eta - np.exp(np.clip(eta, -40, 40))).sum())
    return float((y * eta - np.logaddexp(0.0, eta)).sum())


def fit_glm(X, y, family):
    b = np.zeros(X.shape[1])
    m = float(np.clip(y.mean(), 1e-9, None))
    b[0] = np.log(m) if family == "poisson" else np.log(np.clip(m, 1e-9, 1 - 1e-9) / (1 - np.clip(m, 1e-9, 1 - 1e-9)))
    ll = _loglik(X @ b, y, family)
    for _ in range(100):
        eta = X @ b
        mu = np.exp(np.clip(eta, -40, 40)) if family == "poisson" else 1.0 / (1.0 + np.exp(-eta))
        w = mu if family == "poisson" else mu * (1 - mu)
        step = np.linalg.solve(X.T @ (X * w[:, None]) + 1e-9 * np.eye(X.shape[1]), X.T @ (y - mu))
        t = 1.0
        while t > 1e-6:
            new = _loglik(X @ (b + t * step), y, family)
            if new >= ll - 1e-12:
                break
            t /= 2
        b = b + t * step
        if abs(new - ll) < 1e-10:
            ll = new
            break
        ll = new
    return b


def design(la, centre, quad):
    z = la - centre
    cols = [np.ones_like(z), z] + ([z ** 2] if quad else [])
    return np.column_stack(cols)


def fold_of(name):
    return int(hashlib.sha256(("E1|" + name).encode()).hexdigest(), 16) % 5


def contact_law(d, contact, counts, info, rng):
    m = contact[d]
    cells = [c for c in m.index if c in info and c in m.columns]
    a = m.loc[cells, cells].values.astype(float)
    y_all = counts[d].reindex(index=cells, columns=cells, fill_value=0).values.astype(float)
    off = ~np.eye(len(cells), dtype=bool)
    touch = (a > 0) & off
    pre_idx = np.where(touch)[0]
    la = np.log(a[touch])
    y = y_all[touch]
    centre = float(la.mean())
    out = {"n_cells": len(cells), "n_touching_pairs": int(touch.sum()), "n_connected": int((y > 0).sum()),
           "synapses_at_touching_pairs": float(y.sum()),
           "synapses_at_pairs_without_contact": float(y_all[(a <= 0) & off].sum()),
           "contact_symmetric": bool(np.allclose(a, a.T))}
    folds = np.array([fold_of(cells[i]) for i in pre_idx])
    for family, yy in (("poisson", y), ("logistic", (y > 0).astype(float))):
        b = fit_glm(design(la, centre, False), yy, family)
        boots = []
        for _ in range(N_BOOT):
            pick = rng.integers(0, len(cells), len(cells))
            rows = np.concatenate([np.where(pre_idx == p)[0] for p in pick])
            boots.append(fit_glm(design(la[rows], centre, False), yy[rows], family)[1])
        held = {"null": 0.0, "line": 0.0, "curve": 0.0}
        for f in range(5):
            tr, te = folds != f, folds == f
            b0 = fit_glm(np.ones((tr.sum(), 1)), yy[tr], family)
            held["null"] += _loglik(np.ones((te.sum(), 1)) @ b0, yy[te], family)
            for name, quad in (("line", False), ("curve", True)):
                bb = fit_glm(design(la[tr], centre, quad), yy[tr], family)
                held[name] += _loglik(design(la[te], centre, quad) @ bb, yy[te], family)
        out[family] = {"slope": float(b[1]), "slope_interval": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
                       "heldout_loglik_gain_line_over_null": held["line"] - held["null"],
                       "heldout_loglik_gain_curve_over_line": held["curve"] - held["line"],
                       "curve_gain_as_share_of_line_gain": (held["curve"] - held["line"]) / (held["line"] - held["null"])}
    edges = np.quantile(la, np.linspace(0, 1, 11))
    which = np.clip(np.searchsorted(edges, la, side="right") - 1, 0, 9)
    out["bins"] = [{"mean_log_area": float(la[which == k].mean()), "n": int((which == k).sum()),
                    "share_connected": float((y[which == k] > 0).mean()), "mean_count": float(y[which == k].mean())}
                   for k in range(10)]
    return out


# ---------- two copies of one connection ----------

def two_copy_stats(x, n, p):
    """x of n synapses fall on the first copy, expected share p (number or array)."""
    p = np.broadcast_to(np.asarray(p, float), x.shape)
    v = n * p * (1 - p)
    dev = (x - n * p) ** 2
    return {"n_couples": int(len(x)), "dispersion": float(dev.sum() / v.sum()),
            "rho": float((dev - v).sum() / (n * (n - 1) * p * (1 - p)).sum()),
            "one_copy_empty_observed": float(((x == 0) | (x == n)).mean()),
            "one_copy_empty_expected": float((p ** n + (1 - p) ** n).mean())}


def two_copy_report(x, n, p, cluster, rng):
    """Statistics for couples with n >= 2, by size of n, with a cluster bootstrap and simulated controls."""
    keep = n >= 2
    x, n, cluster = x[keep].astype(float), n[keep].astype(float), np.asarray(cluster)[keep]
    p = np.broadcast_to(np.asarray(p, float), keep.shape)[keep]
    if len(x) == 0:
        return {"n_couples": 0}
    out = two_copy_stats(x, n, p)
    out["by_n"] = {}
    for lo, hi in N_BINS:
        sel = (n >= lo) & (n <= hi)
        if sel.sum() >= 5:
            out["by_n"][f"{lo}-{hi if hi < 10 ** 9 else 'up'}"] = two_copy_stats(x[sel], n[sel], p[sel])
    v = n * p * (1 - p)
    num, den = (x - n * p) ** 2 - v, n * (n - 1) * p * (1 - p)
    ids, inv = np.unique(cluster, return_inverse=True)
    cnum, cden = np.bincount(inv, num), np.bincount(inv, den)
    boots = []
    for _ in range(N_BOOT):
        pick = rng.integers(0, len(ids), len(ids))
        boots.append(cnum[pick].sum() / cden[pick].sum())
    out["rho_interval"] = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]
    ni = n.astype(int)
    null = [two_copy_stats(rng.binomial(ni, p).astype(float), n, p) for _ in range(N_SIM)]
    r0 = 0.1
    alt = []
    for _ in range(N_SIM):
        pi = rng.beta(p * (1 - r0) / r0, (1 - p) * (1 - r0) / r0)
        alt.append(two_copy_stats(rng.binomial(ni, pi).astype(float), n, p)["rho"])
    out["simulated_chance"] = {"rho_mean": float(np.mean([s["rho"] for s in null])),
                               "rho_range": [float(np.percentile([s["rho"] for s in null], 2.5)), float(np.percentile([s["rho"] for s in null], 97.5))],
                               "one_copy_empty_mean": float(np.mean([s["one_copy_empty_observed"] for s in null]))}
    out["simulated_rho_0.1"] = {"rho_mean": float(np.mean(alt))}
    return out


def left_right(counts, contact, info, rng):
    per, pooled = {}, {"x": [], "n": [], "p": [], "pc": [], "has_c": [], "cl": []}
    for d in DATASETS:
        c = counts[d]
        cells = sorted(set(c.index) | set(c.columns) | (set(contact[d].index) if d in contact else set()))
        cells = [k for k in cells if k in info]
        cset = set(cells)
        get = lambda i, j: float(c.at[i, j]) if (i in c.index and j in c.columns) else 0.0  # noqa: E731
        area = (lambda i, j: float(contact[d].at[i, j]) if (i in contact[d].index and j in contact[d].columns) else 0.0) if d in contact else None  # noqa: E731
        xs, ns, a1, a2, cl = [], [], [], [], []
        for i in cells:
            mi = mirror(i, info)
            for j in cells:
                if i == j:
                    continue
                mj = mirror(j, info)
                left_first = (mi != i and i.endswith("L")) or (mi == i and mj != j and j.endswith("L"))
                if not left_first or mi not in cset or mj not in cset or mi == mj:
                    continue
                x, y = get(i, j), get(mi, mj)
                if x + y < 1:
                    continue
                xs.append(x)
                ns.append(x + y)
                cl.append(info[i]["class"])
                if area is not None:
                    a1.append(area(i, j))
                    a2.append(area(mi, mj))
        x, n = np.array(xs), np.array(ns)
        p = float(x.sum() / n.sum())
        res = {"n_couples_with_a_synapse": int(len(x)), "left_share": p, "equal_share": two_copy_report(x, n, p, cl, rng)}
        pooled["x"].append(x)
        pooled["n"].append(n)
        pooled["p"].append(np.full(len(x), p))
        pooled["cl"].append(np.array(cl))
        if area is not None:
            a1, a2 = np.array(a1), np.array(a2)
            ok = (a1 > 0) & (a2 > 0)
            res["share_of_couples_with_contact_on_one_side_only"] = float(((a1 > 0) ^ (a2 > 0)).mean())
            res["share_of_couples_with_no_contact_recorded"] = float(((a1 <= 0) & (a2 <= 0)).mean())
            pc = np.where(ok, a1 / np.where(ok, a1 + a2, 1.0), 0.5)
            res["share_from_contact"] = two_copy_report(x[ok], n[ok], pc[ok], np.array(cl)[ok], rng)
            pooled["pc"].append(pc)
            pooled["has_c"].append(ok)
        else:
            pooled["pc"].append(np.full(len(x), 0.5))
            pooled["has_c"].append(np.zeros(len(x), bool))
        per[d] = res
    cat = {k: np.concatenate(v) for k, v in pooled.items()}
    per["all_animals"] = {"equal_share": two_copy_report(cat["x"], cat["n"], cat["p"], cat["cl"], rng),
                          "share_from_contact": two_copy_report(cat["x"][cat["has_c"]], cat["n"][cat["has_c"]], cat["pc"][cat["has_c"]],
                                                                cat["cl"][cat["has_c"]], rng)}
    return per


# ---------- between animals ----------

def stack(counts, units):
    """Array pairs x 8 for ordered pairs of `units` (a dict cell -> unit) with at least one synapse."""
    frames = []
    for k, d in enumerate(DATASETS):
        c = counts[d].stack()
        c = c[c > 0].reset_index()
        c.columns = ["pre", "post", "n"]
        c["pre"], c["post"] = c["pre"].map(units), c["post"].map(units)
        c = c.dropna()
        c = c[c["pre"] != c["post"]]
        c["a"] = k
        frames.append(c)
    t = pd.concat(frames).groupby(["pre", "post", "a"])["n"].sum().unstack(fill_value=0).reindex(columns=range(8), fill_value=0)
    return t


def pair_of_animals(table, a, b, cluster, rng):
    x, y = table[a].values.astype(float), table[b].values.astype(float)
    n = x + y
    p = float(x.sum() / n.sum())
    keep = n >= 1
    return {"first_animal_share": p, **two_copy_report(x[keep], n[keep], p, np.asarray(cluster)[keep], rng)}


def eight_animals(table, cluster, rng):
    y = table.values.astype(float)
    share = y.sum(axis=0) / y.sum()
    T = y.sum(axis=1)
    keep = T >= 2
    y2, T2, cl = y[keep], T[keep], np.asarray(cluster)[keep]
    A = y.shape[1]

    def stats(yy, TT):
        e = TT[:, None] * share[None, :]
        x2 = ((yy - e) ** 2 / e).sum(axis=1)
        return x2, float(x2.mean() / (A - 1)), float((x2 - (A - 1)).sum() / ((A - 1) * (TT - 1)).sum())

    x2, disp, rho = stats(y2, T2)
    out = {"animal_shares": share.tolist(), "n_pairs_with_a_synapse": int(len(T)), "n_pairs_T_at_least_2": int(keep.sum()),
           "dispersion": disp, "rho": rho, "by_T": {}}
    ids, inv = np.unique(cl, return_inverse=True)
    cnum, cden = np.bincount(inv, x2 - (A - 1)), np.bincount(inv, (A - 1) * (T2 - 1))
    boots = []
    for _ in range(N_BOOT):
        pick = rng.integers(0, len(ids), len(ids))
        boots.append(cnum[pick].sum() / cden[pick].sum())
    out["rho_interval"] = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]
    Ti = T2.astype(int)
    sims = [rng.multinomial(Ti, share).astype(float) for _ in range(N_SIM)]
    sim_stats = [stats(s, T2) for s in sims]
    out["simulated_chance"] = {"rho_mean": float(np.mean([s[2] for s in sim_stats])),
                               "rho_range": [float(np.percentile([s[2] for s in sim_stats], 2.5)), float(np.percentile([s[2] for s in sim_stats], 97.5))]}
    obs_present = (y2 > 0).sum(axis=1)
    exp_hist = np.mean([np.bincount((s > 0).sum(axis=1), minlength=A + 1) for s in sims], axis=0)
    out["animals_present_T_at_least_2"] = {"observed": np.bincount(obs_present, minlength=A + 1)[1:].tolist(),
                                           "expected_under_chance": [float(v) for v in exp_hist[1:]]}
    out["animals_present_all_pairs_observed"] = np.bincount((y > 0).sum(axis=1), minlength=A + 1)[1:].tolist()
    for lo, hi in N_BINS:
        sel = (T2 >= lo) & (T2 <= hi)
        if sel.sum() >= 5:
            _, dd, rr = stats(y2[sel], T2[sel])
            out["by_T"][f"{lo}-{hi if hi < 10 ** 9 else 'up'}"] = {
                "n_pairs": int(sel.sum()), "dispersion": dd, "rho": rr,
                "mean_animals_present_observed": float(obs_present[sel].mean()),
                "mean_animals_present_expected": float(np.mean([(s[sel] > 0).sum(axis=1).mean() for s in sims]))}
    return out


def main():
    rng = np.random.default_rng(20261129)
    neurons, contact, syn, info = load_cells()
    syn = syn[syn["pre"].isin(info) & syn["post"].isin(info) & (syn["pre"] != syn["post"])]
    counts = {d: syn[syn["dataset"] == d].groupby(["pre", "post"]).size().unstack(fill_value=0) for d in DATASETS}
    out = {"label": "EXPLORATORY first look, after the test of C4 had been read. Not a test. Questions fixed in the script before its first run",
           "n_neuron_cells": len(info), "synapse_rows_used": int(len(syn)),
           "synapse_rows_per_animal": {d: int((syn["dataset"] == d).sum()) for d in DATASETS}}

    out["E1_contact_law"] = {d: contact_law(d, contact, counts, info, rng) for d in WITH_CONTACT}
    print("E1 done", flush=True)
    out["E2_left_right"] = left_right(counts, contact, info, rng)
    print("E2 done", flush=True)

    present = [set(contact[d].index) for d in WITH_CONTACT] + [set(counts["Dataset7"].index) | set(counts["Dataset7"].columns)]
    common = sorted(c for c in info if info[c]["embryonic"] and all(c in s for s in present))
    cells_tab = stack(counts, {c: c for c in common})
    cl_cells = [info[i]["class"] for i in cells_tab.index.get_level_values(0)]
    types = pd.read_csv(ROOT / "data/derived/types.tsv", sep="\t")
    unit = {c: t for t, cs in zip(types["type"], types["cells"]) for c in cs.split()}
    types_tab = stack(counts, unit)
    cl_types = list(types_tab.index.get_level_values(0))
    out["E3_between_animals"] = {
        "n_common_embryonic_cells": len(common), "n_types": int(types["type"].nunique()),
        "cells": {"adults_7_and_8": pair_of_animals(cells_tab, 6, 7, cl_cells, rng),
                  "youngest_1_and_2": pair_of_animals(cells_tab, 0, 1, cl_cells, rng),
                  "eight_animals": eight_animals(cells_tab, cl_cells, rng)},
        "types": {"adults_7_and_8": pair_of_animals(types_tab, 6, 7, cl_types, rng),
                  "youngest_1_and_2": pair_of_animals(types_tab, 0, 1, cl_types, rng),
                  "eight_animals": eight_animals(types_tab, cl_types, rng)},
    }
    dest = ROOT / "results/posthoc/laws_first_look.json"
    dest.write_text(json.dumps(out, indent=1))
    print("wrote", dest)

    def short(r):
        return {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if k in
                ("n_couples", "dispersion", "rho", "one_copy_empty_observed", "one_copy_empty_expected")} | {
                "rho_interval": [round(v, 3) for v in r.get("rho_interval", [])],
                "chance_rho_range": [round(v, 3) for v in r.get("simulated_chance", {}).get("rho_range", [])],
                "planted_0.1": round(r.get("simulated_rho_0.1", {}).get("rho_mean", float("nan")), 3)}
    print("E1 slopes (count, presence), curve gain share:")
    for d, r in out["E1_contact_law"].items():
        print(" ", d, r["n_touching_pairs"], "pairs", "count slope", round(r["poisson"]["slope"], 3), [round(v, 3) for v in r["poisson"]["slope_interval"]],
              "presence slope", round(r["logistic"]["slope"], 3), [round(v, 3) for v in r["logistic"]["slope_interval"]],
              "curve share", round(r["poisson"]["curve_gain_as_share_of_line_gain"], 4), round(r["logistic"]["curve_gain_as_share_of_line_gain"], 4))
    print("E2 left and right, all animals:", json.dumps(short(out["E2_left_right"]["all_animals"]["equal_share"])))
    print("E2 with contact shares:", json.dumps(short(out["E2_left_right"]["all_animals"]["share_from_contact"])))
    for lvl in ("cells", "types"):
        e = out["E3_between_animals"][lvl]
        print("E3", lvl, "adults:", json.dumps(short(e["adults_7_and_8"])))
        print("E3", lvl, "youngest:", json.dumps(short(e["youngest_1_and_2"])))
        g = e["eight_animals"]
        print("E3", lvl, "eight animals: dispersion", round(g["dispersion"], 3), "rho", round(g["rho"], 3), [round(v, 3) for v in g["rho_interval"]],
              "chance range", [round(v, 3) for v in g["simulated_chance"]["rho_range"]])
        print("   animals present, observed:", g["animals_present_T_at_least_2"]["observed"])
        print("   animals present, expected:", [round(v) for v in g["animals_present_T_at_least_2"]["expected_under_chance"]])


if __name__ == "__main__":
    main()
