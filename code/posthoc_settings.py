"""POST HOC, written after the test of 29 November 2026 had been read. Not part of the frozen analysis.

Why. In the test the stable model with the true profiles chose gamma 0.3 and lambda 1e-05 on the
development block. Only 8 of the 200 shuffles chose that setting. The permutation p-value is valid
whatever the settings are, because every assignment is tuned by the same rule. The size of the gain
is another matter: lambda also changes how freely the baseline part fits, so part of the gain could
come from the setting and not from the profiles.

What this does.
  A. The baseline model alone on the confirmatory pairs, at every lambda of the grid.
  B. The gene model with the true profiles and with the same 200 shuffles as the test, all at one
     fixed setting. Three fixed settings per contrast: the one the true profiles chose in the test,
     the one most shuffles chose, and the true profiles' gamma with the shuffles' usual lambda.
  C. The primary statistics of the test split into pairs with one held-back type and pairs with two.

  python -I code/posthoc_settings.py [workers]

Reads results/test (never writes there). Writes results/posthoc/settings_check.json.
"""
import json
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import run_stage as R  # noqa: E402
from c4 import model as M  # noqa: E402

FIXED = {"S": {"chosen_by_true": (0.3, 1e-5), "usual_for_shuffles": (0.03, 1e-4), "true_gamma_usual_lambda": (0.3, 1e-4)},
         "V": {"chosen_by_true": (0.1, 1e-3), "usual_for_shuffles": (0.03, 1e-3), "true_gamma_usual_lambda": (0.1, 1e-3)}}
K = 200


def _fixed_task(task):
    perm_seed, wclass = task
    ctx = R._W
    sim = ctx["sims"]["all"]
    if perm_seed is not None:
        idx = M.shuffle_within_class(ctx["cell_class"], np.random.default_rng([perm_seed, 71]))
        sim = sim[np.ix_(idx, idx)]
    kg = M.gene_kernel(ctx["pairs"], sim)
    kb, _ = R._kb(ctx, "area")
    out = {}
    for c in ("S", "V"):
        for name, (gamma, lam) in FIXED[c].items():
            if c == "V" and name == "true_gamma_usual_lambda":
                continue  # the same setting as chosen_by_true for V
            out[c, name] = M.cv_scores(kb, kg, gamma, lam, ctx["pairs"], wclass, c, ctx["type_group"], R.SEEDS,
                                       R.OTHER[c]).astype(np.float32)
    return perm_seed, out


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    frozen = json.loads((R.ROOT / "results/dev/frozen_choices.json").read_text())
    assert frozen["primary_gene_set"] == "all"
    prim = json.loads((R.ROOT / "results/test/primary.json").read_text())
    ctx = R.build_context("test")
    pairs, labels, tg = ctx["pairs"], ctx["labels"], ctx["type_group"]
    wclass = labels["wclass"].values
    conf = pairs["confirmatory"].values
    out = {"label": "POST HOC. Written and run after the test had been read. Cannot change the verdicts",
           "record": R.run_record(), "fixed_settings": {c: {k: list(v) for k, v in d.items()} for c, d in FIXED.items()}}
    t0 = time.time()

    # A. the baseline model alone at every lambda
    kb, _ = R._kb(ctx, "area")
    out["baseline_by_lambda"] = {}
    for c in ("S", "V"):
        row = {}
        for lam in M.LAMBDAS:
            s = M.cv_scores(kb, None, 0.0, lam, pairs, wclass, c, tg, R.SEEDS, R.OTHER[c])
            row[str(lam)] = M.contrast_auc(s, wclass, c, conf)
        out["baseline_by_lambda"][c] = row
    print("baseline by lambda", json.dumps(out["baseline_by_lambda"]), round(time.time() - t0), "s", flush=True)

    # B. fixed settings for every assignment
    tasks = [(None, wclass)] + [(s, wclass) for s in range(K)]
    true, shuf = None, {}
    with R.make_pool("test", workers) as pool:
        for perm_seed, res in pool.imap_unordered(_fixed_task, tasks):
            if perm_seed is None:
                true = res
            else:
                shuf[perm_seed] = res
    order = sorted(shuf)
    out["fixed"] = {}
    for name in ("chosen_by_true", "usual_for_shuffles", "true_gamma_usual_lambda"):
        nv = "chosen_by_true" if name == "true_gamma_usual_lambda" else name
        tr = {"S": true["S", name], "V": true["V", nv]}
        sh = {"S": np.array([shuf[s]["S", name] for s in order]), "V": np.array([shuf[s]["V", nv] for s in order])}
        res = R.analyse(tr, sh, wclass, conf, pairs, tg, 1000, 2026)
        a_s = np.array([M.contrast_auc(x, wclass, "S", conf) for x in sh["S"]])
        res["shuffle_auc_S"] = {"min": float(a_s.min()), "max": float(a_s.max()), "sd": float(a_s.std(ddof=1))}
        out["fixed"][name] = res
        print(name, json.dumps(res["point"]), json.dumps(res["p"]), "D interval", res["intervals"]["D"], flush=True)

    # C. the test's own scores, split by how many held-back types a pair has
    saved = np.load(R.ROOT / "results/test/shuffle_scores.npz")
    tr = {"S": saved["true_S"], "V": saved["true_V"]}
    sh = {"S": saved["S"], "V": saved["V"]}
    is_test = ctx["types"]["split"].values == "test"
    n_test = is_test[pairs["i"].values].astype(int) + is_test[pairs["j"].values].astype(int)
    out["by_held_back_types"] = {}
    for k, name in ((1, "one_held_back_type"), (2, "two_held_back_types")):
        m = n_test == k
        st = M.gain_stats(tr, sh, wclass, m)
        st["n_pairs"] = int(m.sum())
        st["n_S"] = int((m & (wclass == "S")).sum())
        st["n_V"] = int((m & (wclass == "V")).sum())
        st["p"] = {c: M.permutation_p(tr, sh, wclass, m, c) for c in ("S", "V")}
        boot = M.bootstrap(lambda w, m=m: M.gain_stats(tr, sh, wclass, m, w), pairs, tg, 1000, 2026)
        st["intervals"] = {q: M.interval(v) for q, v in boot.items()}
        out["by_held_back_types"][name] = st
    assert (n_test >= 1).sum() == int(conf.sum())
    check = M.gain_stats(tr, sh, wclass, conf)
    assert abs(check["D"] - prim["point"]["D"]) < 1e-9, "saved scores do not reproduce the test's D"
    out["seconds"] = round(time.time() - t0)
    R.jdump(out, R.ROOT / "results/posthoc/settings_check.json")
    print("by held-back types", json.dumps({k: {q: v[q] for q in ("n_pairs", "n_S", "n_V", "rg_S", "rg_V", "gain_S", "gain_V", "D", "p")}
                                            for k, v in out["by_held_back_types"].items()}))
    print("seconds", out["seconds"])


if __name__ == "__main__":
    main()
