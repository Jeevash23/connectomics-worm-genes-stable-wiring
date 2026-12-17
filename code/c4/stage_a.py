"""The primary analysis exactly as frozen at Stage A of the protocol, before Amendment 1.

Kept so that the report can show what the first design gives on the test material.
The verdicts of the study follow the amendments, not this module.
"""
import numpy as np

from .data import CELL_CLASSES
from .model import weighted_auc, type_similarity  # noqa: F401  (unchanged since Stage A)

CONT = ["f_log_area", "f_n_cellpairs", "f_log_area_pre", "f_log_area_post",
        "f_partners_pre", "f_partners_post", "f_cells_pre", "f_cells_post"]
LAMBDAS = [10.0 ** e for e in (-3, -2.5, -2, -1.5, -1, -0.5, 0, 0.5, 1)]
GAMMAS = [0.3, 1.0, 3.0]
N_FOLDS = 5
INNER_FOLDS = 3


def baseline_kernel(pairs):
    x = pairs[CONT].values.astype(float)
    x = (x - x.mean(axis=0)) / x.std(axis=0, ddof=0)
    sq = (x ** 2).sum(axis=1)
    d2 = np.maximum(sq[:, None] + sq[None, :] - 2.0 * x @ x.T, 0.0)
    iu = np.triu_indices(len(x), k=1)
    med = np.median(np.sqrt(d2[iu]))
    k_rbf = np.exp(-d2 / (2.0 * med ** 2))
    onehot = []
    for c in CELL_CLASSES:
        onehot.append((pairs["class_pre"].values == c).astype(float))
    for c in CELL_CLASSES:
        onehot.append((pairs["class_post"].values == c).astype(float))
    for a in CELL_CLASSES:
        for b in CELL_CLASSES:
            onehot.append(((pairs["class_pre"].values == a) & (pairs["class_post"].values == b)).astype(float))
    h = np.array(onehot).T
    k_cat = h @ h.T
    k_cat = k_cat / np.mean(np.diag(k_cat))
    k_rbf = k_rbf / np.mean(np.diag(k_rbf))
    return 0.5 * (k_rbf + k_cat) + 1.0


def gene_kernel(pairs, sim):
    i = pairs["i"].values
    j = pairs["j"].values
    kpre = sim[np.ix_(i, i)]
    kpost = sim[np.ix_(j, j)]
    k = (kpre + kpost + kpre * kpost) / 3.0
    return k / np.mean(np.diag(k))


def _krr_predict(k_tr, y_tr, k_te_tr, lambdas):
    n = k_tr.shape[0]
    mu = y_tr.mean()
    w, q = np.linalg.eigh(k_tr)
    qty = q.T @ (y_tr - mu)
    proj = k_te_tr @ q
    return [proj @ (qty / (w + lam * n)) + mu for lam in lambdas]


def _folds(group_ids, n_folds, rng):
    perm = rng.permutation(len(group_ids))
    fold = np.empty(len(group_ids), dtype=int)
    fold[perm] = np.arange(len(group_ids)) % n_folds
    return fold


def run_cv(kb, kg, pairs, wclass, pos_class, type_group, seeds, match_class=None, use_genes=True, n_folds=N_FOLDS):
    i = pairs["i"].values
    j = pairs["j"].values
    n = len(pairs)
    wclass = np.asarray(wclass)
    is_pos = wclass == pos_class
    is_neg = wclass == "N"
    is_other = (wclass == match_class) if match_class else np.zeros(n, bool)
    n_groups = int(type_group.max()) + 1
    gi, gj = type_group[i], type_group[j]
    total = np.zeros(n)
    for seed in seeds:
        rng = np.random.default_rng([seed, 11])
        fold_of_group = _folds(np.arange(n_groups), n_folds, rng)
        rep_sum = np.zeros(n)
        rep_cnt = np.zeros(n)
        for f in range(n_folds):
            scored = (fold_of_group[gi] == f) | (fold_of_group[gj] == f)
            train_ok = ~scored
            pos_tr = np.flatnonzero(train_ok & is_pos)
            neg_tr = np.flatnonzero(train_ok & is_neg)
            if match_class:
                n_other = int((train_ok & is_other).sum())
                if len(pos_tr) > n_other:
                    sub = np.random.default_rng([seed, f, 23]).choice(len(pos_tr), size=n_other, replace=False)
                    pos_tr = np.sort(pos_tr[sub])
            tr = np.concatenate([pos_tr, neg_tr])
            y = np.concatenate([np.ones(len(pos_tr)), -np.ones(len(neg_tr))])
            te = np.flatnonzero(scored)
            gamma, lam = _tune(kb, kg, tr, y, gi, gj, fold_of_group, f, n_groups, seed, use_genes)
            k_tr = kb[np.ix_(tr, tr)]
            k_te = kb[np.ix_(te, tr)]
            if use_genes:
                k_tr = k_tr + gamma * kg[np.ix_(tr, tr)]
                k_te = k_te + gamma * kg[np.ix_(te, tr)]
            rep_sum[te] += _krr_predict(k_tr, y, k_te, [lam])[0]
            rep_cnt[te] += 1
        total += rep_sum / rep_cnt
    return total / len(seeds)


def _tune(kb, kg, tr, y, gi, gj, fold_of_group, outer_fold, n_groups, seed, use_genes):
    train_groups = np.flatnonzero(fold_of_group != outer_fold)
    rng = np.random.default_rng([seed, outer_fold, 37])
    inner = np.full(n_groups, -1)
    inner[train_groups] = _folds(train_groups, INNER_FOLDS, rng)
    gammas = GAMMAS if use_genes else [0.0]
    acc = np.zeros((len(gammas), len(LAMBDAS)))
    used = 0
    for f in range(INNER_FOLDS):
        val = (inner[gi[tr]] == f) | (inner[gj[tr]] == f)
        a, b = tr[~val], tr[val]
        ya, yb = y[~val], y[val]
        if len(set(yb)) < 2 or len(set(ya)) < 2:
            continue
        used += 1
        for g_idx, gamma in enumerate(gammas):
            k_a = kb[np.ix_(a, a)]
            k_ba = kb[np.ix_(b, a)]
            if use_genes:
                k_a = k_a + gamma * kg[np.ix_(a, a)]
                k_ba = k_ba + gamma * kg[np.ix_(b, a)]
            preds = _krr_predict(k_a, ya, k_ba, LAMBDAS)
            for l_idx, p in enumerate(preds):
                acc[g_idx, l_idx] += weighted_auc(p, (yb > 0).astype(float))
    if used == 0:
        return gammas[len(gammas) // 2], LAMBDAS[len(LAMBDAS) // 2]
    best = np.unravel_index(np.argmax(acc), acc.shape)
    return gammas[best[0]], LAMBDAS[best[1]]


def contrast_stats(scores, wclass, mask, weight=None):
    wclass = np.asarray(wclass)
    out = {}
    for c in ("S", "V"):
        sel = mask & ((wclass == c) | (wclass == "N"))
        pos = (wclass[sel] == c).astype(float)
        w = None if weight is None else weight[sel]
        for m in ("gene", "base"):
            out[f"auc_{c}_{m}"] = weighted_auc(scores[(c, m)][sel], pos, w)
        out[f"delta_{c}"] = out[f"auc_{c}_gene"] - out[f"auc_{c}_base"]
    out["D"] = out["delta_S"] - out["delta_V"]
    return out


def primary(pairs, sim, wclass, type_group, seeds, n_boot, boot_seed, mask):
    """Both contrasts with both models, as in sections 5 and 7 of the Stage A protocol."""
    from .model import bootstrap, interval
    kb = baseline_kernel(pairs)
    kg = gene_kernel(pairs, sim)
    scores = {}
    for c, other in (("S", "V"), ("V", "S")):
        for m, use in (("gene", True), ("base", False)):
            scores[(c, m)] = run_cv(kb, kg, pairs, wclass, c, type_group, seeds, match_class=other, use_genes=use)
    point = contrast_stats(scores, wclass, mask)
    boot = bootstrap(lambda w: contrast_stats(scores, wclass, mask, w), pairs, type_group, n_boot, boot_seed)
    ci = {k: interval(boot[k]) for k in ("delta_S", "delta_V", "D")}
    if not ci["delta_S"][0] > 0:
        verdict = {"H1": "not supported", "H2": "not tested", "H3": "not tested"}
    else:
        h2 = "supported" if ci["D"][0] > 0 else ("contradicted" if ci["D"][1] < 0 else "undecided")
        h3 = (ci["delta_V"][0] <= 0 <= ci["delta_V"][1]) and (ci["delta_V"][1] < 0.5 * point["delta_S"])
        verdict = {"H1": "supported", "H2": h2, "H3": "supported" if h3 else "not established"}
    return {"point": point, "intervals": ci, "verdict": verdict}
