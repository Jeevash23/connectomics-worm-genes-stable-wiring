"""Kernels, kernel ridge regression with held-out neuron types, AUC, the shuffle reference and the bootstrap.

Design of Amendment 1: the gene model with the true expression profiles is compared with the same
model after the profiles are shuffled between neuron types of the same cell class.
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve

from .data import CELL_CLASSES

CONT = ["f_log_area", "f_n_cellpairs", "f_log_area_pre", "f_log_area_post",
        "f_partners_pre", "f_partners_post", "f_cells_pre", "f_cells_post"]
AREA = ["f_log_area", "f_log_area_pre", "f_log_area_post"]
LAMBDAS = [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0]
GAMMAS = [0.03, 0.1, 0.3, 1.0, 3.0]
N_FOLDS = 5
TUNE_SEEDS = [100, 101]


def weighted_auc(score, positive, weight=None):
    """Area under the ROC curve with ties counted half. `positive` is a 0/1 array."""
    score = np.asarray(score, float)
    positive = np.asarray(positive, float)
    w = np.ones_like(score) if weight is None else np.asarray(weight, float)
    _, inv = np.unique(score, return_inverse=True)
    wp = np.bincount(inv, weights=w * positive)
    wn = np.bincount(inv, weights=w * (1.0 - positive))
    tot_p, tot_n = wp.sum(), wn.sum()
    if tot_p <= 0 or tot_n <= 0:
        return float("nan")
    below = np.cumsum(wn) - wn
    return float((wp * (below + 0.5 * wn)).sum() / (tot_p * tot_n))


def type_similarity(z):
    """Similarity of types from standardised expression (types x genes)."""
    z = np.asarray(z, float)
    return z @ z.T / z.shape[1]


def shuffle_within_class(cell_class, rng):
    """A permutation of the types that moves profiles only between types of the same cell class."""
    cell_class = np.asarray(cell_class)
    idx = np.arange(len(cell_class))
    for cc in CELL_CLASSES:
        members = np.flatnonzero(cell_class == cc)
        idx[members] = rng.permutation(members)
    return idx


def baseline_kernel(pairs, use_area=True):
    """Geometry, cell class and type identity. With use_area False the three area features are left out."""
    cols = CONT if use_area else [c for c in CONT if c not in AREA]
    x = pairs[cols].values.astype(float)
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
    i = pairs["i"].values
    j = pairs["j"].values
    k_id = 0.5 * ((i[:, None] == i[None, :]).astype(float) + (j[:, None] == j[None, :]).astype(float))
    return ((k_rbf + k_cat + k_id) / 3.0 + 1.0).astype(np.float32)


def gene_kernel(pairs, sim):
    i = pairs["i"].values
    j = pairs["j"].values
    sim = np.asarray(sim, np.float32)
    k = sim[np.ix_(i, i)]
    kpost = sim[np.ix_(j, j)]
    k = (k + kpost + k * kpost) / np.float32(3.0)
    return k / np.mean(np.diag(k))


def krr_predict(k_tr, y_tr, k_te_tr, lam):
    """Kernel ridge prediction with penalty lam times the number of training pairs."""
    n = k_tr.shape[0]
    mu = y_tr.mean()
    a = k_tr.copy()
    a[np.diag_indices(n)] += lam * n
    alpha = cho_solve(cho_factor(a, lower=True, check_finite=False), y_tr - mu, check_finite=False)
    return k_te_tr @ alpha + mu


def _folds(n_groups, n_folds, rng):
    perm = rng.permutation(n_groups)
    fold = np.empty(n_groups, dtype=int)
    fold[perm] = np.arange(n_groups) % n_folds
    return fold


def cv_scores(kb, kg, gamma, lam, pairs, wclass, pos_class, type_group, seeds, match_class=None, n_folds=N_FOLDS):
    """Held-out-type scores of every universe pair for one contrast (pos_class against N).

    A model is trained on pairs whose two types are both in the training folds and scores every
    pair that has a type in the held-out fold. kg None gives the baseline model.
    Returns the mean score of each pair over folds within a repeat, then over repeats.
    """
    i = pairs["i"].values
    j = pairs["j"].values
    n = len(pairs)
    wclass = np.asarray(wclass)
    is_pos = wclass == pos_class
    is_neg = wclass == "N"
    is_other = (wclass == match_class) if match_class else np.zeros(n, bool)
    n_groups = int(type_group.max()) + 1
    gi, gj = type_group[i], type_group[j]
    present = np.unique(np.concatenate([gi, gj]))
    total = np.zeros(n)
    for seed in seeds:
        fold_of_group = np.full(n_groups, -1)
        fold_of_group[present] = _folds(len(present), n_folds, np.random.default_rng([seed, 11]))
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
            k_tr = kb[np.ix_(tr, tr)].astype(np.float64)
            k_te = kb[np.ix_(te, tr)].astype(np.float64)
            if kg is not None:
                k_tr += gamma * kg[np.ix_(tr, tr)]
                k_te += gamma * kg[np.ix_(te, tr)]
            rep_sum[te] += krr_predict(k_tr, y, k_te, lam)
            rep_cnt[te] += 1
        total += rep_sum / rep_cnt
    return total / len(seeds)


def tune(kb_d, kg_d, pairs_d, wclass_d, pos_class, type_group, match_class=None):
    """Choose gamma and lambda on the development block. Returns (gamma, lambda, auc).

    Every assignment of expression profiles, true or shuffled, is tuned in this same way.
    Ties go to the smaller gamma and the larger lambda. kg_d None tunes the baseline model.
    """
    mask = np.ones(len(pairs_d), bool)
    best = None
    for g in (GAMMAS if kg_d is not None else [0.0]):
        for lam in LAMBDAS:
            s = cv_scores(kb_d, kg_d, g, lam, pairs_d, wclass_d, pos_class, type_group, TUNE_SEEDS, match_class)
            a = contrast_auc(s, wclass_d, pos_class, mask)
            key = (a if np.isfinite(a) else -1.0, -g, lam)
            if best is None or key > best:
                best = key
    return -best[1], best[2], best[0]


def contrast_auc(score, wclass, pos_class, mask, weight=None):
    sel = mask & ((wclass == pos_class) | (wclass == "N"))
    w = None if weight is None else weight[sel]
    return weighted_auc(score[sel], (wclass[sel] == pos_class).astype(float), w)


def gain_stats(true_scores, shuf_scores, wclass, mask, weight=None, contrasts=("S", "V")):
    """AUC with the true profiles, the mean AUC over shuffles, the gain and the relative gain.

    true_scores[c] is a score vector, shuf_scores[c] an array (shuffles x pairs).
    The relative gain is the gain divided by one minus the reference AUC.
    """
    wclass = np.asarray(wclass)
    out = {}
    for c in contrasts:
        a_true = contrast_auc(true_scores[c], wclass, c, mask, weight)
        a_shuf = np.array([contrast_auc(s, wclass, c, mask, weight) for s in shuf_scores[c]])
        ref = float(a_shuf.mean())
        out[f"auc_true_{c}"] = a_true
        out[f"auc_ref_{c}"] = ref
        out[f"gain_{c}"] = a_true - ref
        out[f"rg_{c}"] = (a_true - ref) / (1.0 - ref)
    if "S" in contrasts and "V" in contrasts:
        out["D"] = out["rg_S"] - out["rg_V"]
    return out


def permutation_p(true_scores, shuf_scores, wclass, mask, c):
    """One-sided p-value: the share of profile assignments with an AUC at least that of the true one."""
    wclass = np.asarray(wclass)
    a_true = contrast_auc(true_scores[c], wclass, c, mask)
    a_shuf = np.array([contrast_auc(s, wclass, c, mask) for s in shuf_scores[c]])
    return float((1 + (a_shuf >= a_true).sum()) / (len(a_shuf) + 1))


def bootstrap(stat_fn, pairs, type_group, n_boot, seed):
    """Resample sibling groups of types. stat_fn(weight) returns a dict of numbers."""
    rng = np.random.default_rng([seed, 53])
    n_groups = int(type_group.max()) + 1
    gi = type_group[pairs["i"].values]
    gj = type_group[pairs["j"].values]
    draws = {}
    for _ in range(n_boot):
        m = rng.multinomial(n_groups, np.full(n_groups, 1.0 / n_groups)).astype(float)
        for k, v in stat_fn(m[gi] * m[gj]).items():
            draws.setdefault(k, []).append(v)
    return {k: np.array(v) for k, v in draws.items()}


def interval(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return [float("nan"), float("nan")]
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]


def decide(point, intervals, p_s):
    """Verdicts on H1, H2 and H3 by the rules of Amendment 1."""
    if not p_s <= 0.05:
        return {"H1": "not supported", "H2": "not tested", "H3": "not tested"}
    if not np.all(np.isfinite(intervals["D"])):
        return {"H1": "supported", "H2": "undecided", "H3": "not established"}
    d = intervals["D"]
    h2 = "supported" if d[0] > 0 else ("contradicted" if d[1] < 0 else "undecided")
    v = intervals["rg_V"]
    h3 = (v[0] <= 0 <= v[1]) and (v[1] < 0.5 * point["rg_S"])
    return {"H1": "supported", "H2": h2, "H3": "supported" if h3 else "not established"}
