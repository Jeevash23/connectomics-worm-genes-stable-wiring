"""Stages of C4, as amended by Amendments 1 and 2.

  python code/run_stage.py selfcheck             gates G1 to G4
  python code/run_stage.py dev [workers]         gate G7 and the choices made in development
  python code/run_stage.py sim [workers]         gates G5, G5b and G6 on simulated classes
  python code/run_stage.py freeze                writes the frozen choices and prints file digests
  python code/run_stage.py test [workers]        the confirmatory primary analysis, run once
  python code/run_stage.py secondary [workers]   the secondary analyses, after the test

Run from the study folder. Only the test and secondary stages read wiring classes of pairs with a test type.
"""
import hashlib
import json
import multiprocessing as mp
import pathlib
import platform
import shutil
import sys
import tempfile
import time

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from c4 import data as D  # noqa: E402
from c4 import model as M  # noqa: E402

ROOT = pathlib.Path(".")
SEEDS = [0, 1, 2, 3, 4]
N_BOOT = 2000
K_PRIMARY = 200
K_SECONDARY = 100
TOP_VARIABLE = 5000
GENE_SETS_ALL = ["all", "top5000"] + list(D.GENE_SETS)
OTHER = {"S": "V", "V": "S"}


def jdump(obj, path):
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, sort_keys=True, default=_tojson))


def _tojson(o):
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def run_record():
    import scipy
    return {"python": sys.version.split()[0], "machine": platform.machine(), "system": platform.system(),
            "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
            "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}


def gene_matrix(z, var_order, which, paths):
    if which == "all":
        return z.values
    if which == "top5000":
        return z[var_order[:TOP_VARIABLE]].values
    genes = [g for g in D.load_gene_set(paths, which) if g in z.columns]
    return z[genes].values


def build_context(stage):
    """Everything a worker needs. Kernels are always built over the whole pair universe."""
    paths = D.Paths(ROOT)
    types, unmapped = D.load_types(paths)
    pairs = D.build_pairs(paths, types)
    labels = D.build_labels(paths, types, pairs, stage)
    z, var_order = D.load_expression(paths, types)
    group_names = sorted(set(types["group"]))
    type_group = np.array([group_names.index(g) for g in types["group"]])
    sims, n_genes = {}, {}
    for name in GENE_SETS_ALL:
        zm = gene_matrix(z, var_order, name, paths)
        sims[name] = M.type_similarity(zm)
        n_genes[name] = int(zm.shape[1])
    dev_idx = np.flatnonzero(~pairs["confirmatory"].values)
    return {"paths": paths, "types": types, "pairs": pairs, "labels": labels, "z": z, "var_order": var_order,
            "type_group": type_group, "sims": sims, "n_genes": n_genes, "cell_class": types["cell_class"].values,
            "dev_idx": dev_idx, "pairs_dev": pairs.iloc[dev_idx].reset_index(drop=True), "kb": {}}


_W = {}


def _init_worker(stage):
    _W.clear()
    _W.update(build_context(stage))


def _kb(ctx, variant):
    """The baseline kernel over the universe and its development block."""
    if variant not in ctx["kb"]:
        k = M.baseline_kernel(ctx["pairs"], use_area=(variant == "area"))
        d = ctx["dev_idx"]
        ctx["kb"][variant] = (k, k[np.ix_(d, d)])
    return ctx["kb"][variant]


def _score_task(task):
    """Tune on the development block, then score, for one assignment of expression profiles to types."""
    tag, wclass, contrasts, match, perm_seed, seeds, variant, gene_set, scope = task
    ctx = _W
    sim = ctx["sims"][gene_set]
    if perm_seed is not None:
        idx = M.shuffle_within_class(ctx["cell_class"], np.random.default_rng([perm_seed, 71]))
        sim = sim[np.ix_(idx, idx)]
    kg = M.gene_kernel(ctx["pairs"], sim)
    kb, kb_d = _kb(ctx, variant)
    d = ctx["dev_idx"]
    kg_d = kg[np.ix_(d, d)]
    wd = wclass[d]
    tg = ctx["type_group"]
    out, chosen = {}, {}
    for c in contrasts:
        other = OTHER.get(c) if match else None
        gamma, lam, _ = M.tune(kb_d, kg_d, ctx["pairs_dev"], wd, c, tg, other)
        chosen[c] = (gamma, lam)
        if scope == "dev":
            s = np.full(len(wclass), np.nan, np.float32)
            s[d] = M.cv_scores(kb_d, kg_d, gamma, lam, ctx["pairs_dev"], wd, c, tg, seeds, other)
        else:
            s = M.cv_scores(kb, kg, gamma, lam, ctx["pairs"], wclass, c, tg, seeds, other).astype(np.float32)
        out[c] = s
    return tag, perm_seed, out, chosen


def score_assignments(pool, wclass, k, seeds, contrasts=("S", "V"), match=True, variant="area",
                      gene_set="all", scope="all", seed_base=0):
    """Scores with the true profiles and with k shuffles, each tuned in the same way."""
    tasks = [(0, wclass, contrasts, match, None, seeds, variant, gene_set, scope)]
    tasks += [(0, wclass, contrasts, match, seed_base + s, seeds, variant, gene_set, scope) for s in range(k)]
    true, shuf, ch_true, ch_shuf = None, {}, None, {}
    for _, perm_seed, out, chosen in pool.imap_unordered(_score_task, tasks):
        if perm_seed is None:
            true, ch_true = out, chosen
        else:
            shuf[perm_seed], ch_shuf[perm_seed] = out, chosen
    order = sorted(shuf)
    settings = {"true": {c: list(ch_true[c]) for c in contrasts},
                "shuffles": {c: [list(ch_shuf[s][c]) for s in order] for c in contrasts}}
    return true, {c: np.array([shuf[s][c] for s in order]) for c in contrasts}, settings


def analyse(true, shuf, wclass, mask, pairs, type_group, n_boot, boot_seed, contrasts=("S", "V")):
    point = M.gain_stats(true, shuf, wclass, mask, contrasts=contrasts)
    boot = M.bootstrap(lambda w: M.gain_stats(true, shuf, wclass, mask, w, contrasts=contrasts),
                       pairs, type_group, n_boot, boot_seed)
    return {"point": point, "intervals": {k: M.interval(v) for k, v in boot.items()},
            "p": {c: M.permutation_p(true, shuf, wclass, mask, c) for c in contrasts}}


def make_pool(stage, workers):
    ctx = mp.get_context("fork" if platform.system() == "Linux" else "spawn")
    return ctx.Pool(workers, initializer=_init_worker, initargs=(stage,))


def setting_counts(settings, c):
    """How often each (gamma, lambda) was chosen over the shuffles."""
    tally = {}
    for g, lam in settings["shuffles"][c]:
        tally[f"{g}|{lam}"] = tally.get(f"{g}|{lam}", 0) + 1
    return tally


# ---------------------------------------------------------------- selfcheck (G1 to G4)

def stage_selfcheck():
    out = {"record": run_record()}
    paths = D.Paths(ROOT)
    types, unmapped = D.load_types(paths)
    cells = [c for cs in types["cells"] for c in cs.split()]
    out["G1"] = {"n_types": int(len(types)), "min_cells": int(types["n_cells"].min()),
                 "cells_unique": len(cells) == len(set(cells)), "n_unmapped_cells": len(unmapped),
                 "split_counts": types.groupby(["cell_class", "split"]).size().unstack(fill_value=0).to_dict(),
                 "siblings_together": bool(all(types.groupby("group")["split"].nunique() == 1))}
    out["G1"]["pass"] = bool(out["G1"]["min_cells"] >= 1 and out["G1"]["cells_unique"] and out["G1"]["siblings_together"])
    (ROOT / "data/derived").mkdir(parents=True, exist_ok=True)
    types.to_csv(ROOT / "data/derived/types.tsv", sep="\t", index=False)
    pathlib.Path(ROOT / "data/derived/unmapped_cells.txt").write_text("\n".join(unmapped) + "\n")

    totals = D.table_class_totals(paths)
    out["G2"] = {"totals": totals, "pass": totals == {"S": 829, "D": 298, "V": 1995, "P": 554}}

    # G2b: the synapse table reads as expected. Rows with a cell of a test type are not looked at.
    dev_types = set(types.loc[types["split"] == "dev", "type"])
    cell_type = {c: t for t, cs in zip(types["type"], types["cells"]) for c in cs.split()}
    syn = pd.read_csv(paths.synapses, usecols=["dataset", "pre", "post"])
    names_ok = bool(syn["dataset"].isin(D.DATASETS).all())
    devrow = syn["pre"].map(cell_type).isin(dev_types) & syn["post"].map(cell_type).isin(dev_types)
    pairs = D.build_pairs(paths, types)
    pairs.to_csv(ROOT / "data/derived/pairs_features.tsv", sep="\t", index=False)
    lab_a = D.build_labels(paths, types, pairs, "dev")
    has_test = pairs["confirmatory"].values
    dev_lab = lab_a[~has_test]
    classified = dev_lab["wclass"].isin(["S", "D", "V"])
    out["G2b"] = {"dataset_names_ok": names_ok, "n_dev_rows": int(devrow.sum()),
                  "dev_rows_per_dataset": syn.loc[devrow, "dataset"].value_counts().reindex(D.DATASETS, fill_value=0).to_dict(),
                  "classified_dev_pairs": int(classified.sum()),
                  "classified_dev_pairs_with_a_synapse": int((dev_lab.loc[classified, "n_present"] > 0).sum()),
                  "stable_dev_pairs_in_at_least_7_datasets": int((dev_lab.loc[dev_lab["wclass"] == "S", "n_present"] >= 7).sum()),
                  "stable_dev_pairs": int((dev_lab["wclass"] == "S").sum()),
                  "unclassified_dev_pairs": int((dev_lab["wclass"] == "U").sum())}
    out["G2b"]["pass"] = bool(names_ok and out["G2b"]["n_dev_rows"] > 0 and
                              out["G2b"]["classified_dev_pairs_with_a_synapse"] == out["G2b"]["classified_dev_pairs"])

    # G3: development classes must not depend on any row that involves a cell of a test type.
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="c4-g3-"))
    try:
        shutil.copytree(paths.w, tmp / "data/raw/witvliet-nature2021")
        shutil.copytree(paths.c, tmp / "data/raw/cengen-connectivity-analysis")
        p2 = D.Paths(tmp)
        rng = np.random.default_rng(7)
        tab = pd.read_csv(p2.classes)
        sealed = ~(tab["pre"].map(cell_type).isin(dev_types) & tab["post"].map(cell_type).isin(dev_types))
        tab.loc[sealed, "classification"] = rng.permutation(tab.loc[sealed, "classification"].values)
        tab.to_csv(p2.classes, index=False)
        syn2 = pd.read_csv(p2.synapses)
        sealed = ~(syn2["pre"].map(cell_type).isin(dev_types) & syn2["post"].map(cell_type).isin(dev_types))
        syn2.loc[sealed, "dataset"] = rng.permutation(syn2.loc[sealed, "dataset"].values)
        syn2 = syn2[~(sealed & (rng.random(len(syn2)) < 0.3))]
        syn2.to_csv(p2.synapses, index=False)
        lab_b = D.build_labels(p2, types, pairs, "dev")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    out["G3"] = {"sealed_pairs_have_no_class": bool((lab_a.loc[has_test, "wclass"] == "").all()),
                 "identical_when_sealed_rows_scrambled": bool(lab_a.equals(lab_b)),
                 "n_dev_pairs": int((~has_test).sum()), "n_confirmatory_pairs": int(has_test.sum())}
    out["G3"]["pass"] = out["G3"]["sealed_pairs_have_no_class"] and out["G3"]["identical_when_sealed_rows_scrambled"]

    # G4: numbers.
    from scipy.stats import mannwhitneyu
    rng = np.random.default_rng(3)
    s = np.round(rng.normal(size=400), 1)
    y = (rng.random(400) < 0.3).astype(float)
    u = mannwhitneyu(s[y == 1], s[y == 0], alternative="two-sided").statistic / ((y == 1).sum() * (y == 0).sum())
    a1 = M.weighted_auc(s, y)
    a2 = M.weighted_auc(s, y, np.ones(400))
    w = rng.integers(0, 4, size=400).astype(float)
    a3 = M.weighted_auc(s, y, w)
    a4 = M.weighted_auc(np.repeat(s, w.astype(int)), np.repeat(y, w.astype(int)))
    x = rng.normal(size=(60, 5))
    yy = np.sign(rng.normal(size=60))
    xt = rng.normal(size=(15, 5))
    lam = 0.3
    dual = M.krr_predict(x @ x.T, yy, xt @ x.T, lam)
    beta = np.linalg.solve(x.T @ x + lam * 60 * np.eye(5), x.T @ (yy - yy.mean()))
    primal = xt @ beta + yy.mean()
    ctx = build_context("dev")
    kb, kb_d = _kb(ctx, "area")
    d = ctx["dev_idx"]
    kg_d = M.gene_kernel(ctx["pairs"], ctx["sims"]["all"])[np.ix_(d, d)]
    fake = np.where(np.random.default_rng(5).random(len(d)) < 0.3, "S", "N")
    r1 = M.cv_scores(kb_d, kg_d, 1.0, 0.1, ctx["pairs_dev"], fake, "S", ctx["type_group"], [0])
    r2 = M.cv_scores(kb_d, kg_d, 1.0, 0.1, ctx["pairs_dev"], fake, "S", ctx["type_group"], [0])
    idx = M.shuffle_within_class(ctx["cell_class"], np.random.default_rng(1))
    same_class = bool((ctx["cell_class"][idx] == ctx["cell_class"]).all() and sorted(idx) == list(range(len(idx))))
    out["G4"] = {"auc_vs_scipy": abs(a1 - u), "unit_weights": abs(a1 - a2), "integer_weights": abs(a3 - a4),
                 "dual_vs_primal": float(np.max(np.abs(dual - primal))), "repeat_identical": bool(np.array_equal(r1, r2)),
                 "shuffle_stays_in_class": same_class}
    out["G4"]["pass"] = bool(out["G4"]["auc_vs_scipy"] < 1e-12 and out["G4"]["unit_weights"] < 1e-12 and
                             out["G4"]["integer_weights"] < 1e-12 and out["G4"]["dual_vs_primal"] < 1e-8 and
                             out["G4"]["repeat_identical"] and same_class)
    out["n_genes"] = ctx["n_genes"]
    jdump(out, ROOT / "results/dev/selfcheck.json")
    print(json.dumps({k: v.get("pass") for k, v in out.items() if isinstance(v, dict) and "pass" in v}))
    print(json.dumps(out["G2b"]), json.dumps(out["G3"]))
    print(json.dumps(out["G4"], default=_tojson), json.dumps(out["n_genes"]))


# ---------------------------------------------------------------- development (G7)

def load_taylor(paths):
    c = paths.c / "connectome_data"
    m = np.loadtxt(c / "102820_nerve_ring_connectome.csv", delimiter=",")
    rows = [x.strip() for x in open(c / "102820_nerve_ring_connectome_row_neurons.csv").read().split() if x.strip()]
    cols = [x.strip() for x in open(c / "102820_nerve_ring_connectome_column_neurons.csv").read().split() if x.strip()]
    return pd.DataFrame(m, index=rows, columns=cols)


def taylor_positive(paths, pairs, orientation):
    assert orientation in ("row_is_pre", "row_is_post")
    t = load_taylor(paths)
    vals = []
    for pre, post in zip(pairs["pre"], pairs["post"]):
        a, b = (pre, post) if orientation == "row_is_pre" else (post, pre)
        vals.append(bool(a in t.index and b in t.columns and t.loc[a, b] > 0))
    return np.array(vals)


def stage_dev(workers=4):
    ctx = build_context("dev")
    pairs, tg, d = ctx["pairs"], ctx["type_group"], ctx["dev_idx"]
    wclass = ctx["labels"]["wclass"].values
    wd = wclass[d]
    dev_mask = ~pairs["confirmatory"].values
    kb, kb_d = _kb(ctx, "area")
    out = {"record": run_record(), "label": "development, tuning only, not results",
           "n_types_dev": int((ctx["types"]["split"] == "dev").sum()), "n_pairs_dev": int(len(d)),
           "class_counts_dev": pd.Series(wd).value_counts().to_dict(), "grid": {}}
    base = {}
    for c in ("S", "V"):
        _, lam, auc = M.tune(kb_d, None, ctx["pairs_dev"], wd, c, tg, OTHER[c])
        base[c] = {"lambda": lam, "auc": auc}
    out["baseline"] = base
    for which in ("all", "top5000"):
        kg_d = M.gene_kernel(pairs, ctx["sims"][which])[np.ix_(d, d)]
        res = {}
        for c in ("S", "V"):
            g, lam, auc = M.tune(kb_d, kg_d, ctx["pairs_dev"], wd, c, tg, OTHER[c])
            res[c] = {"gamma": g, "lambda": lam, "auc": auc}
        out["grid"][which] = res
        print(which, json.dumps(res), flush=True)
    which = "all" if out["grid"]["all"]["S"]["auc"] >= out["grid"]["top5000"]["S"]["auc"] else "top5000"
    out["primary_gene_set"] = which
    out["sim_targets"] = {"auc_S_base": base["S"]["auc"], "auc_V_base": base["V"]["auc"]}
    with make_pool("dev", workers) as pool:
        true, shuf, settings = score_assignments(pool, wclass, 100, SEEDS, gene_set=which, scope="dev")
    res = analyse(true, shuf, wclass, dev_mask, pairs, tg, 500, 1)
    out["dev_run"] = {**res, "verdict": M.decide(res["point"], res["intervals"], res["p"]["S"]),
                      "settings_true": settings["true"],
                      "settings_shuffles": {c: setting_counts(settings, c) for c in ("S", "V")}}
    ori = {}
    for o in ("row_is_pre", "row_is_post"):
        pos = taylor_positive(ctx["paths"], ctx["pairs_dev"], o)
        ori[o] = float(np.mean(pos[wd == "S"])) - float(np.mean(pos[wd == "N"]))
    ori["chosen"] = max(("row_is_pre", "row_is_post"), key=lambda o: ori[o])
    out["taylor_orientation"] = ori
    jdump(out, ROOT / "results/dev/dev_summary.json")
    print("primary gene set:", which, "| baseline:", json.dumps(base))
    print("dev run:", json.dumps(out["dev_run"]["point"]), json.dumps(out["dev_run"]["p"]), out["dev_run"]["verdict"])
    print("settings true:", settings["true"], "| shuffles:", json.dumps(out["dev_run"]["settings_shuffles"]))
    print("class counts:", out["class_counts_dev"], "| taylor:", ori)


# ---------------------------------------------------------------- simulations (G5, G5b, G6)

def _zs(x):
    return (x - x.mean()) / x.std()


def _planted(pairs, zmat, rule, rng):
    """A planted gene rule. "dense" uses the leading principal components of expression, which the
    gene kernel can represent. "sparse" uses ten products of single random genes."""
    zi, zj = pairs["i"].values, pairs["j"].values
    if rule == "dense":
        u, s, _ = np.linalg.svd(zmat - zmat.mean(axis=0), full_matrices=False)
        pc = u[:, :5] * s[:5]
        pc = (pc - pc.mean(axis=0)) / pc.std(axis=0)
        perm = rng.permutation(5)
        g = pc[zi, rng.integers(5)] + pc[zj, rng.integers(5)]
        for k in range(5):
            g = g + rng.choice([-1.0, 1.0]) * pc[zi, k] * pc[zj, perm[k]]
    else:
        genes = rng.choice(zmat.shape[1], size=22, replace=False)
        g = zmat[zi, genes[0]] + zmat[zj, genes[1]]
        for k in range(10):
            g = g + rng.choice([-1.0, 1.0]) * zmat[zi, genes[2 + 2 * k]] * zmat[zj, genes[3 + 2 * k]]
    return _zs(g)


def simulate_classes(pairs, zmat, sizes, beta_s, beta_v, c_s, c_v, rule, rng):
    """Simulated classes on real features. Each class follows contact area and its own planted rule."""
    n_s, n_v, n_other = sizes
    n = len(pairs)
    b = _zs(pairs["f_log_area"].values)
    g_s = _planted(pairs, zmat, rule, rng)
    g_v = _planted(pairs, zmat, rule, rng)
    cls = np.array(["N"] * n, dtype=object)
    free = np.ones(n, bool)
    other = rng.choice(n, size=n_other, replace=False)
    cls[other] = "D"
    free[other] = False
    key = np.where(free, beta_s * b + c_s * g_s + rng.gumbel(size=n), -np.inf)
    s_idx = np.argsort(-key)[:n_s]
    cls[s_idx] = "S"
    free[s_idx] = False
    key = np.where(free, beta_v * b + c_v * g_v + rng.gumbel(size=n), -np.inf)
    cls[np.argsort(-key)[:n_v]] = "V"
    cls = cls.astype(str)
    info = {}
    for c, beta, cc, g in (("S", beta_s, c_s, g_s), ("V", beta_v, c_v, g_v)):
        sel = (cls == c) | (cls == "N")
        pos = (cls[sel] == c).astype(float)
        a_area = M.weighted_auc(b[sel], pos)
        a_full = M.weighted_auc((beta * b + cc * g)[sel], pos)
        info[f"area_auc_{c}"] = a_area
        info[f"oracle_rg_{c}"] = (a_full - a_area) / (1.0 - a_area)
    return cls, info


def _calibrate(fn, target, lo, hi, iters=14):
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if fn(mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def stage_sim(workers=6):
    ctx = build_context("dev")
    pairs, tg = ctx["pairs"], ctx["type_group"]
    dev = json.loads((ROOT / "results/dev/dev_summary.json").read_text())
    which = dev["primary_gene_set"]
    zmat = gene_matrix(ctx["z"], ctx["var_order"], which, ctx["paths"])
    counts, n_dev, n = dev["class_counts_dev"], dev["n_pairs_dev"], len(pairs)
    sizes = (int(round(counts.get("S", 0) / n_dev * n)), int(round(counts.get("V", 0) / n_dev * n)),
             int(round((n_dev - counts.get("S", 0) - counts.get("V", 0) - counts.get("N", 0)) / n_dev * n)))
    mask = pairs["confirmatory"].values

    def mean_info(key, bs, bv, cs, cv, rule, tag, reps=6):
        return float(np.mean([simulate_classes(pairs, zmat, sizes, bs, bv, cs, cv, rule,
                                               np.random.default_rng([r, tag]))[1][key] for r in range(reps)]))

    beta_s = _calibrate(lambda x: mean_info("area_auc_S", x, 0.0, 0.0, 0.0, "dense", 5), dev["sim_targets"]["auc_S_base"], 0.0, 12.0)
    beta_v = _calibrate(lambda x: mean_info("area_auc_V", beta_s, x, 0.0, 0.0, "dense", 6), dev["sim_targets"]["auc_V_base"], 0.0, 12.0)
    # name, rule, target relative gain for S, target for V, number of sets
    plan = [("null", "dense", 0.0, 0.0, 20), ("s_only_0.50", "dense", 0.50, 0.0, 20),
            ("both_0.50", "dense", 0.50, 0.50, 20), ("s_only_0.25", "dense", 0.25, 0.0, 10),
            ("sparse_s_only_0.50", "sparse", 0.50, 0.0, 10)]
    strength, sets = {}, []
    for name, rule, t_s, t_v, n_sets in plan:
        c_s = 0.0 if t_s == 0 else _calibrate(lambda x: mean_info("oracle_rg_S", beta_s, beta_v, x, 0.0, rule, 9, 8), t_s, 0.0, 20.0)
        c_v = 0.0 if t_v == 0 else _calibrate(lambda x: mean_info("oracle_rg_V", beta_s, beta_v, c_s, x, rule, 10, 8), t_v, 0.0, 20.0)
        strength[name] = {"c_s": c_s, "c_v": c_v}
        for k in range(n_sets):
            rng = np.random.default_rng([k, 977, len(sets)])
            cls, info = simulate_classes(pairs, zmat, sizes, beta_s, beta_v, c_s, c_v, rule, rng)
            sets.append({"condition": name, "k": k, "cls": cls, "info": info})
    tasks = []
    for sid, st in enumerate(sets):
        tasks.append((sid, st["cls"], ("S", "V"), True, None, [0, 1], "area", which, "all"))
        tasks += [(sid, st["cls"], ("S", "V"), True, 1000 + s, [0, 1], "area", which, "all") for s in range(39)]
    true, shuf = {}, {}
    t0 = time.time()
    with make_pool("dev", workers) as pool:
        for done, (sid, perm_seed, out, _) in enumerate(pool.imap_unordered(_score_task, tasks, chunksize=2), 1):
            if perm_seed is None:
                true[sid] = out
            else:
                shuf.setdefault(sid, {})[perm_seed] = out
            if done % 400 == 0:
                print(done, "of", len(tasks), "fits,", round(time.time() - t0), "s", flush=True)
    rows = []
    for sid, st in enumerate(sets):
        sh = {c: np.array([shuf[sid][s][c] for s in sorted(shuf[sid])]) for c in ("S", "V")}
        res = analyse(true[sid], sh, st["cls"], mask, pairs, tg, 300, sid)
        verdict = M.decide(res["point"], res["intervals"], res["p"]["S"])
        rows.append({"condition": st["condition"], "k": st["k"], **st["info"], "point": res["point"],
                     "D_interval": res["intervals"]["D"], "p_S": res["p"]["S"], "p_V": res["p"]["V"], **verdict})
    out = {"record": run_record(), "label": "simulated classes on real features, gates G5, G5b and G6",
           "primary_gene_set": which, "n_pairs": n, "sizes_S_V_other": list(sizes),
           "beta_s": beta_s, "beta_v": beta_v, "strength": strength, "sets": rows, "summary": {}}
    for name, _, _, _, _ in plan:
        rs = [r for r in rows if r["condition"] == name]
        mean = lambda f: float(np.mean([f(r) for r in rs]))  # noqa: E731
        out["summary"][name] = {
            "n": len(rs), "mean_oracle_rg_S": mean(lambda r: r["oracle_rg_S"]), "mean_oracle_rg_V": mean(lambda r: r["oracle_rg_V"]),
            "mean_rg_S": mean(lambda r: r["point"]["rg_S"]), "mean_rg_V": mean(lambda r: r["point"]["rg_V"]),
            "mean_gain_S": mean(lambda r: r["point"]["gain_S"]), "mean_gain_V": mean(lambda r: r["point"]["gain_V"]),
            "mean_D": mean(lambda r: r["point"]["D"]), "n_D_positive": int(sum(r["point"]["D"] > 0 for r in rs)),
            "mean_auc_ref_S": mean(lambda r: r["point"]["auc_ref_S"]), "mean_auc_ref_V": mean(lambda r: r["point"]["auc_ref_V"]),
            "n_p_S_at_most_0.05": int(sum(r["p_S"] <= 0.05 for r in rs)),
            "n_p_V_at_most_0.05": int(sum(r["p_V"] <= 0.05 for r in rs)),
            "n_D_interval_above_0": int(sum(r["D_interval"][0] > 0 for r in rs)),
            "n_D_interval_below_0": int(sum(r["D_interval"][1] < 0 for r in rs)),
            "n_H1_supported": int(sum(r["H1"] == "supported" for r in rs)),
            "n_H2_supported": int(sum(r["H2"] == "supported" for r in rs)),
            "n_H2_contradicted": int(sum(r["H2"] == "contradicted" for r in rs)),
            "n_H3_supported": int(sum(r["H3"] == "supported" for r in rs)),
        }
    sm = out["summary"]
    out["G5"] = {"pass": bool(sm["null"]["n_H1_supported"] <= 2 and sm["null"]["n_H2_supported"] <= 2)}
    out["G5b"] = {"pass": bool(sm["both_0.50"]["n_H2_supported"] <= 2)}
    out["G6"] = {"pass": bool(sm["s_only_0.50"]["n_H1_supported"] >= 16 and sm["s_only_0.50"]["n_H2_supported"] >= 16)}
    jdump(out, ROOT / "results/dev/simulation.json")
    print(json.dumps(sm, indent=1))
    print("G5", out["G5"], "G5b", out["G5b"], "G6", out["G6"], "seconds", round(time.time() - t0))


# ---------------------------------------------------------------- freeze

FROZEN_KEYS = ("primary_gene_set", "baseline_lambda", "taylor_orientation")


def stage_freeze():
    dev = json.loads((ROOT / "results/dev/dev_summary.json").read_text())
    choices = {"primary_gene_set": dev["primary_gene_set"],
               "baseline_lambda": {c: dev["baseline"][c]["lambda"] for c in ("S", "V")},
               "taylor_orientation": dev["taylor_orientation"]["chosen"]}
    check_frozen(choices)
    jdump(choices, ROOT / "results/dev/frozen_choices.json")
    files = ["PROTOCOL.md", "AMENDMENTS.md", "REVIEW-before-freeze.md", "requirements.txt", "run_on_mac.sh",
             "data/raw/MANIFEST.json", "data/derived/types.tsv", "data/derived/pairs_features.tsv",
             "results/dev/selfcheck.json", "results/dev/dev_summary.json", "results/dev/simulation.json",
             "results/dev/frozen_choices.json"]
    files += sorted(str(p) for p in (ROOT / "code").rglob("*.py"))
    for f in files:
        h = hashlib.sha256((ROOT / f).read_bytes()).hexdigest() if (ROOT / f).exists() else "MISSING"
        print(f"| `{f}` | `{h}` |")


def check_frozen(choices):
    assert set(FROZEN_KEYS) <= set(choices), "frozen choices incomplete"
    assert choices["primary_gene_set"] in ("all", "top5000")
    assert choices["taylor_orientation"] in ("row_is_pre", "row_is_post")
    assert all(float(choices["baseline_lambda"][c]) > 0 for c in ("S", "V"))


# ---------------------------------------------------------------- the test (primary analysis)

def stage_test(workers=3):
    outdir = ROOT / "results/test"
    if (outdir / "primary.json").exists():
        sys.exit("results/test/primary.json exists. The test runs once and is never overwritten.")
    frozen = json.loads((ROOT / "results/dev/frozen_choices.json").read_text())
    check_frozen(frozen)
    ctx = build_context("test")
    load_taylor(ctx["paths"])
    pairs, labels, tg = ctx["pairs"], ctx["labels"], ctx["type_group"]
    wclass = labels["wclass"].values
    conf = pairs["confirmatory"].values
    which = frozen["primary_gene_set"]
    outdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with make_pool("test", workers) as pool:
        true, shuf, settings = score_assignments(pool, wclass, K_PRIMARY, SEEDS, gene_set=which)
    res = analyse(true, shuf, wclass, conf, pairs, tg, N_BOOT, 2026)
    verdict = M.decide(res["point"], res["intervals"], res["p"]["S"])
    kb, _ = _kb(ctx, "area")
    base = {c: M.cv_scores(kb, None, 0.0, frozen["baseline_lambda"][c], pairs, wclass, c, tg, SEEDS, match_class=OTHER[c])
            for c in ("S", "V")}

    def base_fn(w=None):
        return {f"auc_base_{c}": M.contrast_auc(base[c], wclass, c, conf, w) for c in ("S", "V")}
    base_boot = M.bootstrap(base_fn, pairs, tg, N_BOOT, 2025)
    test_only = np.isin(pairs["pre"], ctx["types"].loc[ctx["types"]["split"] == "test", "type"]) & \
        np.isin(pairs["post"], ctx["types"].loc[ctx["types"]["split"] == "test", "type"])
    prim = {"record": run_record(), "label": "prospective, confirmatory pairs", "primary_gene_set": which,
            "k_shuffles": K_PRIMARY, "repeats": len(SEEDS), "n_boot": N_BOOT, "seconds": round(time.time() - t0),
            "n_types": int(len(ctx["types"])), "n_pairs": int(len(pairs)), "n_confirmatory": int(conf.sum()),
            "class_counts_all": pd.Series(wclass).value_counts().to_dict(),
            "class_counts_confirmatory": pd.Series(wclass[conf]).value_counts().to_dict(),
            "point": res["point"], "intervals": res["intervals"], "p": res["p"], "verdict": verdict,
            "settings_true": settings["true"], "settings_shuffles": {c: setting_counts(settings, c) for c in ("S", "V")},
            "baseline_model": {"point": base_fn(), "intervals": {k: M.interval(v) for k, v in base_boot.items()}},
            "pairs_of_two_test_types": {"n_pairs": int(test_only.sum()), **M.gain_stats(true, shuf, wclass, test_only),
                                        "p": {c: M.permutation_p(true, shuf, wclass, test_only, c) for c in ("S", "V")}},
            "not_confirmatory_dev_pairs": M.gain_stats(true, shuf, wclass, ~conf)}
    scores = pairs[["pre", "post", "confirmatory"]].copy()
    scores["wclass"] = wclass
    scores["n_present"] = labels["n_present"].values
    for c in ("S", "V"):
        scores[f"score_true_{c}"] = true[c]
        scores[f"score_shuffled_mean_{c}"] = shuf[c].mean(axis=0)
        scores[f"score_base_{c}"] = base[c]
    for dname in D.DATASETS:
        scores["count_" + dname] = labels[dname].values
    scores.to_csv(outdir / "pair_scores.tsv", sep="\t", index=False, float_format="%.8g")
    np.savez_compressed(outdir / "shuffle_scores.npz", S=shuf["S"], V=shuf["V"], true_S=true["S"], true_V=true["V"])
    jdump(prim, outdir / "primary.json")
    print("PRIMARY", json.dumps(prim["point"]), json.dumps(prim["p"]), json.dumps(verdict), prim["seconds"], "s", flush=True)
    print("intervals", json.dumps(prim["intervals"]))
    print("baseline", json.dumps(prim["baseline_model"]), "| settings", json.dumps(prim["settings_true"]))


# ---------------------------------------------------------------- secondary analyses

def stage_secondary(workers=3):
    outdir = ROOT / "results/test"
    if not (outdir / "primary.json").exists():
        sys.exit("Run the test first.")
    frozen = json.loads((ROOT / "results/dev/frozen_choices.json").read_text())
    check_frozen(frozen)
    sec_path = outdir / "secondary.json"
    sec = json.loads(sec_path.read_text()) if sec_path.exists() else {"label": "secondary, cannot change the verdicts"}
    ctx = build_context("test")
    pairs, labels, tg = ctx["pairs"], ctx["labels"], ctx["type_group"]
    wclass = labels["wclass"].values
    conf = pairs["confirmatory"].values
    which = frozen["primary_gene_set"]
    is_n = wclass == "N"
    t0 = time.time()
    saved = np.load(outdir / "shuffle_scores.npz")

    if "transfer" not in sec:
        wt = np.where(wclass == "V", "T", np.where(is_n, "N", "x")).astype(str)
        sec["transfer"] = {"k_shuffles": K_PRIMARY, **analyse({"T": saved["true_S"]}, {"T": saved["S"]}, wt, conf,
                                                             pairs, tg, 1000, 2027, contrasts=("T",))}
        npres = labels["n_present"].values
        diff = saved["true_S"] - saved["S"].mean(axis=0)
        rows = []
        for k in range(9):
            sel = conf & (npres == k) & np.isin(wclass, ["S", "D", "V", "N"])
            rows.append({"n_datasets": k, "n_pairs": int(sel.sum()),
                         "mean_true_minus_shuffled": float(diff[sel].mean()) if sel.any() else None})
        sec["by_n_datasets"] = rows
        jdump(sec, sec_path)

    pool = make_pool("test", workers)

    def secondary(name, wcls, contrasts=("S", "V"), match=True, variant="area", gene_set=which, seed=0, extra=None):
        if name in sec:
            return
        tr, sh, st = score_assignments(pool, wcls, K_SECONDARY, SEEDS, contrasts=contrasts, match=match,
                                       variant=variant, gene_set=gene_set, seed_base=5000)
        r = analyse(tr, sh, wcls, conf, pairs, tg, 1000, seed, contrasts=contrasts)
        r.update({"k_shuffles": K_SECONDARY, "settings_true": st["true"]})
        if extra:
            r.update(extra)
        sec[name] = r
        jdump(sec, sec_path)
        print("secondary", name, json.dumps(r["point"]), json.dumps(r["p"]), round(time.time() - t0), "s", flush=True)

    secondary("baseline_without_area", wclass, variant="noarea", seed=2032)
    for gs in D.GENE_SETS:
        secondary("gene_set_" + gs, wclass, gene_set=gs, seed=2040, extra={"n_genes": ctx["n_genes"][gs]})
    wd = np.where(wclass == "D", "S", np.where(is_n, "N", "x")).astype(str)
    secondary("dynamic", wd, contrasts=("S",), match=False, seed=2028, extra={"n_positive": int(((wd == "S") & conf).sum())})
    secondary("without_matching", wclass, match=False, seed=2029)
    cnt = labels[D.DATASETS].values
    thr = float(np.percentile(cnt[wclass == "V"].max(axis=1), 75))
    ww = wclass.astype(object).copy()
    ww[(wclass == "S") & (labels["Dataset8"].values > thr)] = "Sx"
    ww = ww.astype(str)
    secondary("weak_stable", ww, seed=2030, extra={"threshold_dataset8_count": thr,
                                                   "n_weak_S_confirmatory": int(((ww == "S") & conf).sum())})
    tpos = taylor_positive(ctx["paths"], pairs, frozen["taylor_orientation"])
    wtay = np.where(tpos, "S", np.where(is_n, "N", "x")).astype(str)
    secondary("taylor_wiring", wtay, contrasts=("S",), match=False, seed=2031,
              extra={"n_positive": int(((wtay == "S") & conf).sum())})
    pool.close()
    pool.join()

    # The primary analysis exactly as frozen at Stage A, for the record.
    if not (outdir / "stage_a_primary.json").exists():
        from c4 import stage_a
        ra = stage_a.primary(pairs, ctx["sims"][which], wclass, tg, list(range(20)), N_BOOT, 2026, conf)
        ra.update({"record": run_record(),
                   "label": "the Stage A design, kept for the record. The verdicts of the study follow the amendments"})
        jdump(ra, outdir / "stage_a_primary.json")
        print("stage A design", json.dumps(ra["point"]), json.dumps(ra["verdict"]), round(time.time() - t0), "s", flush=True)
    sec["seconds"] = round(time.time() - t0)
    jdump(sec, sec_path)
    print("SECONDARY DONE", sec["seconds"], "s")


if __name__ == "__main__":
    stage = sys.argv[1]
    args = [int(a) for a in sys.argv[2:]]
    {"selfcheck": stage_selfcheck, "dev": stage_dev, "sim": stage_sim, "freeze": stage_freeze,
     "test": stage_test, "secondary": stage_secondary}[stage](*args)
