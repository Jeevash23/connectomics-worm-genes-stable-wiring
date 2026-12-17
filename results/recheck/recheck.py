"""Independent recheck of C4 headline numbers from saved pair and shuffle scores.

Written from the Amendment 1 definitions only. Does not import or read the study code.
"""
import json
import sys
import numpy as np
import pandas as pd

import pathlib  # noqa: E402
STUDY = str(pathlib.Path(__file__).resolve().parents[2])  # the top of the repository
OUT = "."  # the current folder (the study wrote to a scratch folder and copied the output here)
SEED = 918273645
NBOOT = 2000

d = pd.read_csv(f"{STUDY}/results/test/pair_scores.tsv", sep="\t")
types = pd.read_csv(f"{STUDY}/data/derived/types.tsv", sep="\t")
z = np.load(f"{STUDY}/results/test/shuffle_scores.npz")
SH = {"S": z["S"], "V": z["V"]}
K = SH["S"].shape[0]

checks = {}
checks["n_rows_tsv"] = len(d)
checks["npz_shapes"] = {k: list(z[k].shape) for k in z.files}
checks["maxabs_true_S_npz_vs_tsv"] = float(np.max(np.abs(z["true_S"] - d["score_true_S"].to_numpy())))
checks["maxabs_true_V_npz_vs_tsv"] = float(np.max(np.abs(z["true_V"] - d["score_true_V"].to_numpy())))
checks["nan_tsv_true"] = int(d[["score_true_S", "score_true_V"]].isna().sum().sum())
checks["nan_npz"] = {k: int(np.isnan(z[k]).sum()) for k in z.files}
checks["types_missing_from_types_tsv"] = sorted((set(d.pre) | set(d.post)) - set(types.type))
checks["types_in_types_tsv_not_in_pairs"] = sorted(set(types.type) - (set(d.pre) | set(d.post)))
checks["self_pairs"] = int((d.pre == d.post).sum())
checks["duplicate_pairs"] = int(d.duplicated(["pre", "post"]).sum())
checks["wclass_all"] = d.wclass.value_counts().to_dict()
checks["confirmatory_values"] = {str(k): int(v) for k, v in d.confirmatory.value_counts(dropna=False).items()}
checks["n_groups"] = int(types.group.nunique())
checks["n_types"] = int(len(types))
checks["split_counts"] = types.split.value_counts().to_dict()
# shuffle columns identical to true? (shuffle rows equal to true scores)
for c in "SV":
    checks[f"shuffles_identical_to_true_{c}"] = int(np.sum(np.all(np.isclose(SH[c], z[f"true_{c}"][None, :]), axis=1)))
    checks[f"distinct_shuffle_rows_{c}"] = int(len(np.unique(SH[c].round(10), axis=0)))
    if "score_shuffled_mean_" + c in d.columns:
        checks[f"maxabs_shuffle_mean_{c}_npz_vs_tsv"] = float(
            np.max(np.abs(SH[c].mean(0) - d["score_shuffled_mean_" + c].to_numpy())))

conf = d.confirmatory.astype(str).str.lower().eq("true").to_numpy()
t2g = dict(zip(types.type, types.group))
t2s = dict(zip(types.type, types.split))
groups = sorted(types.group.unique())
g_index = {g: i for i, g in enumerate(groups)}
gpre_all = np.array([g_index[t2g[t]] for t in d.pre])
gpost_all = np.array([g_index[t2g[t]] for t in d.post])
both_test = np.array([(t2s[a] == "test") and (t2s[b] == "test") for a, b in zip(d.pre, d.post)])


class Contrast:
    """Precompute sort orders and tie structure for true + K shuffle score vectors."""

    def __init__(self, mask, c):
        wc = d.wclass.to_numpy()
        sel = mask & np.isin(wc, [c, "N"])
        self.idx = np.flatnonzero(sel)
        self.pos = (wc[self.idx] == c)
        self.npos = int(self.pos.sum())
        self.nneg = int((~self.pos).sum())
        scores = np.vstack([d["score_true_" + c].to_numpy()[None, self.idx], SH[c][:, self.idx]])  # (K+1, n)
        self.orders, self.starts, self.ends = [], [], []
        for s in scores:
            o = np.argsort(s, kind="mergesort")
            ss = s[o]
            n = len(ss)
            newgrp = np.r_[True, ss[1:] != ss[:-1]]
            gid = np.cumsum(newgrp) - 1
            gstart = np.flatnonzero(newgrp)
            gend = np.r_[gstart[1:], n] - 1
            self.orders.append(o)
            self.starts.append(gstart[gid])  # first sorted index of my tie group
            self.ends.append(gend[gid])  # last sorted index of my tie group
        self.scores = scores

    def aucs(self, w):
        """w: (B, n) weights over self.idx pairs. Returns (B, K+1) weighted AUCs."""
        B = w.shape[0]
        out = np.empty((B, len(self.orders)))
        wpos_tot = (w * self.pos).sum(1)
        wneg_tot = (w * ~self.pos).sum(1)
        denom = wpos_tot * wneg_tot
        for k, (o, st, en) in enumerate(zip(self.orders, self.starts, self.ends)):
            ws = w[:, o]
            ps = self.pos[o]
            cneg = np.cumsum(ws * ~ps, axis=1)
            cneg0 = np.concatenate([np.zeros((B, 1)), cneg], axis=1)  # cneg0[:, j] = sum of first j
            below = cneg0[:, st]
            within = cneg0[:, en + 1] - below
            num = (ws * ps * (below + 0.5 * within)).sum(1)
            with np.errstate(invalid="ignore", divide="ignore"):
                out[:, k] = num / denom
        return out


def brute_auc(s, pos):
    a, b = s[pos], s[~pos]
    return float(((a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()) / (len(a) * len(b)))


def point_stats(mask, label):
    res = {"n_pairs": int(mask.sum()), "wclass_counts": d.wclass[mask].value_counts().to_dict()}
    rg = {}
    for c in "SV":
        C = Contrast(mask, c)
        A = C.aucs(np.ones((1, len(C.idx))))[0]
        # brute-force check for true and two shuffles
        for k in (0, 1, K):
            bf = brute_auc(C.scores[k], C.pos)
            assert abs(bf - A[k]) < 1e-12, (label, c, k, bf, A[k])
        true, sh = A[0], A[1:]
        ref = sh.mean()
        gain = true - ref
        rgc = gain / (1 - ref)
        rg[c] = rgc
        res[c] = {
            "n_pos": C.npos, "n_neg": C.nneg,
            "A_true": true, "reference": ref, "gain": gain, "RG": rgc,
            "p_perm": (1 + int(np.sum(sh >= true))) / (K + 1),
            "n_shuffles_ge_true": int(np.sum(sh >= true)),
            "n_shuffles_within_0.002": int(np.sum(np.abs(sh - true) <= 0.002)),
            "max_shuffle_auc": float(sh.max()), "min_shuffle_auc": float(sh.min()),
            "sd_shuffle_auc": float(sh.std(ddof=1)),
        }
    res["D"] = rg["S"] - rg["V"]
    return res


results = {"checks": checks, "seed": SEED, "K": K, "n_boot": NBOOT}
results["confirmatory"] = point_stats(conf, "conf")
results["confirmatory_both_test"] = point_stats(conf & both_test, "conf_test")

# bootstrap over sibling groups
rng = np.random.default_rng(SEED)
G = len(groups)
M = rng.multinomial(G, np.full(G, 1.0 / G), size=NBOOT).astype(float)  # (B, G)
boot = {}
for c in "SV":
    C = Contrast(conf, c)
    w = M[:, gpre_all[C.idx]] * M[:, gpost_all[C.idx]]
    A = C.aucs(w)
    true, ref = A[:, 0], A[:, 1:].mean(1)
    boot["gain_" + c] = true - ref
    boot["RG_" + c] = (true - ref) / (1 - ref)
boot["D"] = boot["RG_S"] - boot["RG_V"]
ci = {}
for k, v in boot.items():
    ok = np.isfinite(v)
    ci[k] = {"lo": float(np.percentile(v[ok], 2.5)), "hi": float(np.percentile(v[ok], 97.5)),
             "n_finite": int(ok.sum()), "boot_mean": float(v[ok].mean())}
results["bootstrap_ci_confirmatory"] = ci

with open(f"{OUT}/recheck_results.json", "w") as f:
    json.dump(results, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))


def f6(x):
    return f"{x:.6f}"


print(json.dumps(checks, indent=1, default=str))
for lab in ("confirmatory", "confirmatory_both_test"):
    r = results[lab]
    print(f"\n== {lab}: n_pairs={r['n_pairs']} counts={r['wclass_counts']}")
    for c in "SV":
        s = r[c]
        print(f"  {c}: npos={s['n_pos']} nneg={s['n_neg']} A={f6(s['A_true'])} ref={f6(s['reference'])} "
              f"gain={f6(s['gain'])} RG={f6(s['RG'])} p={f6(s['p_perm'])} (#ge={s['n_shuffles_ge_true']}) "
              f"within0.002={s['n_shuffles_within_0.002']} max={f6(s['max_shuffle_auc'])} "
              f"min={f6(s['min_shuffle_auc'])} sd={f6(s['sd_shuffle_auc'])}")
    print(f"  D={f6(r['D'])}")
print("\n== bootstrap 95% CI (confirmatory)")
for k, v in ci.items():
    print(f"  {k}: [{f6(v['lo'])}, {f6(v['hi'])}] finite={v['n_finite']} mean={f6(v['boot_mean'])}")
