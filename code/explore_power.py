"""Exploration on simulated labels only, after gate G6 failed (29 November 2026).

Question: does a logistic version of the gene model recover a planted gene rule better than the
kernel ridge model of Amendments 1 and 2? Nothing here reads a real wiring class of any pair.
The simulated sets are the same ones the gate run used, so the two can be compared set by set.

  python -I code/explore_power.py [workers] [sets per condition] [shuffles] [tag]

Model tried here. A kernel logistic baseline is fitted on the baseline kernel. The gene model
starts from that fit and takes Newton steps of the logistic model with kernel K_B + gamma K_G.
Lambda is the baseline's. Gamma is tuned on the development block for every assignment of profiles.
"""
import json
import multiprocessing as mp
import pathlib
import sys
import time

import numpy as np
from scipy.linalg import cho_factor, cho_solve

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import run_stage as R  # noqa: E402
from c4 import model as M  # noqa: E402

LAMS_B = [1e-5, 1e-4, 1e-3, 1e-2, 1e-1]
GAMMAS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
SEEDS = [0, 1]
STEPS = (1, 3)
CRIT = {"lam": "auc", "gamma": "auc"}   # "auc" or "dev" (held-out deviance), set from the command line
OFFSET = {"null": 0, "s_only_0.50": 20, "both_0.50": 40, "s_only_0.25": 60, "sparse_s_only_0.50": 70}


def sigmoid(f):
    return 1.0 / (1.0 + np.exp(-np.clip(f, -35.0, 35.0)))


def objective(f, alpha, y, lam_n):
    return float(np.sum(np.logaddexp(0.0, f) - y * f) + 0.5 * lam_n * (alpha @ f))


def newton(k, y, f, lam_n):
    """One Newton step of penalised kernel logistic regression from the function values f."""
    p = sigmoid(f)
    w = np.maximum(p * (1.0 - p), 1e-6)
    sw = np.sqrt(w)
    a = k * sw[:, None] * sw[None, :]
    a[np.diag_indices_from(a)] += lam_n
    rhs = sw * f + (y - p) / sw
    return sw * cho_solve(cho_factor(a, lower=True, overwrite_a=True, check_finite=False), rhs, check_finite=False)


def klr_fit(k, y, lam_n, max_iter=40, tol=1e-7):
    """Damped Newton to convergence. Returns alpha and the fitted function values."""
    n = len(y)
    alpha, f = np.zeros(n), np.zeros(n)
    obj = objective(f, alpha, y, lam_n)
    for _ in range(max_iter):
        a_new = newton(k, y, f, lam_n)
        f_new = k @ a_new
        o_new = objective(f_new, a_new, y, lam_n)
        t = 1.0
        while o_new > obj + 1e-9 and t > 1e-3:
            t *= 0.5
            a_try = alpha + t * (a_new - alpha)
            f_try = f + t * (f_new - f)
            o_new = objective(f_try, a_try, y, lam_n)
            if o_new <= obj + 1e-9:
                a_new, f_new = a_try, f_try
        done = abs(obj - o_new) <= tol * (abs(obj) + 1.0)
        if o_new <= obj + 1e-9:
            alpha, f, obj = a_new, f_new, o_new
        if done:
            break
    return alpha, f


def merit(score, wclass, c):
    """Larger is better. AUC, or minus the mean held-out deviance of the contrast's pairs."""
    sel = (wclass == c) | (wclass == "N")
    y = (wclass[sel] == c).astype(float)
    f = score[sel]
    return -float(np.mean(np.logaddexp(0.0, f) - y * f))


def fold_plan(pairs, wclass, pos_class, type_group, seeds, match_class):
    """The folds, training pairs and matching draws of model.cv_scores, as a list."""
    i, j = pairs["i"].values, pairs["j"].values
    n = len(pairs)
    wclass = np.asarray(wclass)
    is_pos, is_neg = wclass == pos_class, wclass == "N"
    is_other = (wclass == match_class) if match_class else np.zeros(n, bool)
    n_groups = int(type_group.max()) + 1
    gi, gj = type_group[i], type_group[j]
    present = np.unique(np.concatenate([gi, gj]))
    plan = []
    for seed in seeds:
        fold_of_group = np.full(n_groups, -1)
        fold_of_group[present] = M._folds(len(present), M.N_FOLDS, np.random.default_rng([seed, 11]))
        for f in range(M.N_FOLDS):
            scored = (fold_of_group[gi] == f) | (fold_of_group[gj] == f)
            pos_tr = np.flatnonzero(~scored & is_pos)
            neg_tr = np.flatnonzero(~scored & is_neg)
            if match_class:
                n_other = int((~scored & is_other).sum())
                if len(pos_tr) > n_other:
                    sub = np.random.default_rng([seed, f, 23]).choice(len(pos_tr), size=n_other, replace=False)
                    pos_tr = np.sort(pos_tr[sub])
            tr = np.concatenate([pos_tr, neg_tr])
            y = np.concatenate([np.ones(len(pos_tr)), np.zeros(len(neg_tr))])
            plan.append((seed, tr, y, np.flatnonzero(scored)))
    return plan


def aggregate(plan, preds, n):
    """Mean over folds within a repeat, then over repeats, as in model.cv_scores."""
    total = np.zeros(n)
    seeds = sorted({p[0] for p in plan})
    for seed in seeds:
        s, c = np.zeros(n), np.zeros(n)
        for (sd, _, _, te), pr in zip(plan, preds):
            if sd == seed:
                s[te] += pr
                c[te] += 1
        total += s / c
    return total / len(seeds)


def fit_baselines(kb, plan, lam):
    out = []
    for _, tr, y, te in plan:
        k_tr = kb[np.ix_(tr, tr)].astype(np.float64)
        alpha, f = klr_fit(k_tr, y, lam * len(tr))
        out.append({"f_tr": f, "f_te": kb[np.ix_(te, tr)].astype(np.float64) @ alpha})
    return out


def gene_scores(kb, kg, plan, base, gamma, lam, steps, n):
    """Scores after each number of Newton steps in `steps`, starting from the baseline fit."""
    preds = {s: [] for s in steps}
    for (_, tr, y, te), b in zip(plan, base):
        k_tr = kb[np.ix_(tr, tr)].astype(np.float64) + gamma * kg[np.ix_(tr, tr)]
        k_te = kb[np.ix_(te, tr)].astype(np.float64) + gamma * kg[np.ix_(te, tr)]
        f = b["f_tr"]
        for s in range(1, max(steps) + 1):
            alpha = newton(k_tr, y, f, lam * len(tr))
            if s in steps:
                preds[s].append(k_te @ alpha)
            if s < max(steps):
                f = k_tr @ alpha
    return {s: aggregate(plan, preds[s], n) for s in steps}


def run_set(task):
    sid, cond, k, cls, which, n_shuf = task
    t0 = time.time()
    ctx = R._W
    pairs, tg, d, pairs_d = ctx["pairs"], ctx["type_group"], ctx["dev_idx"], ctx["pairs_dev"]
    kb, kb_d = R._kb(ctx, "area")
    n, wd = len(pairs), cls[d]
    mask, ones_d = pairs["confirmatory"].values, np.ones(len(d), bool)
    plans, base, lam_b, base_auc = {}, {}, {}, {}
    for c in ("S", "V"):
        plan_d = fold_plan(pairs_d, wd, c, tg, M.TUNE_SEEDS, R.OTHER[c])
        best = None
        for lam in LAMS_B:
            fits = fit_baselines(kb_d, plan_d, lam)
            sc = aggregate(plan_d, [x["f_te"] for x in fits], len(wd))
            a = M.contrast_auc(sc, wd, c, ones_d) if CRIT["lam"] == "auc" else merit(sc, wd, c)
            key = (a if np.isfinite(a) else -1e9, lam)
            if best is None or key > best[0]:
                best = (key, fits)
        lam_b[c] = best[0][1]
        plans[c, "dev"], base[c, "dev"] = plan_d, best[1]
        plans[c, "all"] = fold_plan(pairs, cls, c, tg, SEEDS, R.OTHER[c])
        base[c, "all"] = fit_baselines(kb, plans[c, "all"], lam_b[c])
        base_auc[c] = M.contrast_auc(aggregate(plans[c, "all"], [x["f_te"] for x in base[c, "all"]], n), cls, c, mask)
    t_base = time.time() - t0

    def assignment(perm_seed):
        sim = ctx["sims"][which]
        if perm_seed is not None:
            idx = M.shuffle_within_class(ctx["cell_class"], np.random.default_rng([perm_seed, 71]))
            sim = sim[np.ix_(idx, idx)]
        kg = M.gene_kernel(pairs, sim)
        kg_d = kg[np.ix_(d, d)]
        out, gam = {}, {}
        for c in ("S", "V"):
            best = None
            for g in GAMMAS:
                s = gene_scores(kb_d, kg_d, plans[c, "dev"], base[c, "dev"], g, lam_b[c], (1,), len(wd))[1]
                a = M.contrast_auc(s, wd, c, ones_d) if CRIT["gamma"] == "auc" else merit(s, wd, c)
                key = (a if np.isfinite(a) else -1e9, -g)
                if best is None or key > best:
                    best = key
            gam[c] = -best[1]
            out[c] = gene_scores(kb, kg, plans[c, "all"], base[c, "all"], gam[c], lam_b[c], STEPS, n)
        return out, gam

    true, gam_true = assignment(None)
    shuf = [assignment(1000 + s)[0] for s in range(n_shuf)]
    row = {"sid": sid, "condition": cond, "k": k, "lam_b": lam_b, "gamma_true": gam_true,
           "base_auc": base_auc, "seconds_baseline": round(t_base), "variants": {}}
    for st in STEPS:
        tr = {c: true[c][st] for c in ("S", "V")}
        sh = {c: np.array([x[c][st] for x in shuf]) for c in ("S", "V")}
        res = R.analyse(tr, sh, cls, mask, pairs, tg, 300, sid)
        row["variants"][f"steps{st}"] = {"point": res["point"], "D_interval": res["intervals"]["D"],
                                         "rg_S_interval": res["intervals"]["rg_S"], "rg_V_interval": res["intervals"]["rg_V"],
                                         "p_S": res["p"]["S"], "p_V": res["p"]["V"],
                                         **M.decide(res["point"], res["intervals"], res["p"]["S"])}
    row["seconds"] = round(time.time() - t0)
    return row


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    n_shuf = int(sys.argv[3]) if len(sys.argv) > 3 else 19
    tag = sys.argv[4] if len(sys.argv) > 4 else "explore1"
    conds = sys.argv[5].split(",") if len(sys.argv) > 5 else ["s_only_0.50", "both_0.50", "null"]
    if len(sys.argv) > 6:
        CRIT["lam"], CRIT["gamma"] = sys.argv[6].split(",")
    ctx = R.build_context("dev")
    pairs = ctx["pairs"]
    gate = json.loads((R.ROOT / "results/dev/simulation.json").read_text())
    dev = json.loads((R.ROOT / "results/dev/dev_summary.json").read_text())
    which = gate["primary_gene_set"]
    zmat = R.gene_matrix(ctx["z"], ctx["var_order"], which, ctx["paths"])
    sizes = tuple(gate["sizes_S_V_other"])
    old = {(r["condition"], r["k"]): r for r in gate["sets"]}
    tasks = []
    for cond in conds:
        st = gate["strength"][cond]
        rule = "sparse" if cond.startswith("sparse") else "dense"
        for k in range(per):
            sid = OFFSET[cond] + k
            cls, info = R.simulate_classes(pairs, zmat, sizes, gate["beta_s"], gate["beta_v"], st["c_s"], st["c_v"],
                                           rule, np.random.default_rng([k, 977, sid]))
            assert abs(info["area_auc_S"] - old[cond, k]["area_auc_S"]) < 1e-12, "not the gate run's set"
            tasks.append((sid, cond, k, cls, which, n_shuf))
    del dev
    rows, t0 = [], time.time()
    out_path = R.ROOT / f"results/dev/power-explore/{tag}.json"
    with R.make_pool("dev", workers) as pool:
        for row in pool.imap_unordered(run_set, tasks):
            o = old[row["condition"], row["k"]]
            row["krr_gate_run"] = {"point": o["point"], "D_interval": o["D_interval"], "p_S": o["p_S"], "p_V": o["p_V"],
                                   "H1": o["H1"], "H2": o["H2"], "H3": o["H3"]}
            rows.append(row)
            v = row["variants"]["steps1"]
            print(row["condition"], row["k"], "base", {c: round(a, 4) for c, a in row["base_auc"].items()},
                  "krr rgS %.3f rgV %.3f" % (o["point"]["rg_S"], o["point"]["rg_V"]),
                  "| step1 rgS %.3f rgV %.3f pS %.3f D[%.3f,%.3f]" % (v["point"]["rg_S"], v["point"]["rg_V"], v["p_S"], *v["D_interval"]),
                  "| step3 rgS %.3f rgV %.3f" % (row["variants"]["steps3"]["point"]["rg_S"], row["variants"]["steps3"]["point"]["rg_V"]),
                  row["seconds"], "s", flush=True)
            R.jdump({"label": "exploration on simulated labels only, not a result", "record": R.run_record(),
                     "shuffles": n_shuf, "criteria": dict(CRIT), "rows": sorted(rows, key=lambda r: r["sid"])}, out_path)
    summary = {}
    for cond in conds:
        rs = [r for r in rows if r["condition"] == cond]
        summary[cond] = {}
        for name, get in [("krr_gate_run", lambda r: r["krr_gate_run"])] + [(f"steps{s}", lambda r, s=s: r["variants"][f"steps{s}"]) for s in STEPS]:
            vs = [get(r) for r in rs]
            summary[cond][name] = {
                "n": len(vs), "mean_rg_S": float(np.mean([v["point"]["rg_S"] for v in vs])),
                "mean_rg_V": float(np.mean([v["point"]["rg_V"] for v in vs])),
                "mean_D": float(np.mean([v["point"]["D"] for v in vs])),
                "mean_auc_ref_S": float(np.mean([v["point"]["auc_ref_S"] for v in vs])),
                "mean_auc_ref_V": float(np.mean([v["point"]["auc_ref_V"] for v in vs])),
                "n_p_S_at_most_0.05": int(sum(v["p_S"] <= 0.05 for v in vs)),
                "n_p_V_at_most_0.05": int(sum(v["p_V"] <= 0.05 for v in vs)),
                "n_D_interval_above_0": int(sum(v["D_interval"][0] > 0 for v in vs)),
                "n_D_interval_below_0": int(sum(v["D_interval"][1] < 0 for v in vs)),
                "n_H2_supported": int(sum(v["H2"] == "supported" for v in vs)),
            }
    R.jdump({"label": "exploration on simulated labels only, not a result", "record": R.run_record(),
             "shuffles": n_shuf, "criteria": dict(CRIT), "summary": summary, "rows": sorted(rows, key=lambda r: r["sid"])}, out_path)
    print(json.dumps(summary, indent=1))
    print("seconds", round(time.time() - t0))


if __name__ == "__main__":
    main()
