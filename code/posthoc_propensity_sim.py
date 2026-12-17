"""POST HOC, written after the test of 29 November 2026 had been read. Simulated classes only.

Question. The test found a larger relative gain from the true profiles for stable than for variable
pairs. Would one gene-shaped propensity, with chance deciding in which animals a synapse appears,
give the same picture? If it does, the result does not show that stable wiring is specified in a
different way from variable wiring.

The model simulated. Every pair has one propensity
    eta = offset + beta * contact area + c * gene rule + sigma * u,
where u is a standard normal number of the pair that no feature knows. In each of eight animals the
synapse is present with probability sigmoid(eta), independently. A pair is "S" if the synapse is
present in at least 7 animals, "N" if in none, and "V" otherwise. There is one gene rule, and it acts
on S and V through the same propensity.
beta and offset are set so that the expected numbers of S and V pairs equal the real ones.
sigma is set so that contact area alone orders S against N as well as the baseline model did in
development (the same target as in the gates). Without u, contact area would separate S from N perfectly.
c is set so that the gene rule, known exactly, removes a given share of the S-against-N ordering errors.

The frozen pipeline of the test is then run unchanged (39 shuffles, 2 repeats, 300 resamples, as in the gates).

  python -I code/posthoc_propensity_sim.py [workers]

Writes results/posthoc/propensity_sim.json.
"""
import json
import pathlib
import sys
import time

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import run_stage as R  # noqa: E402
from c4 import model as M  # noqa: E402

N_ANIMALS = 8
PLAN = [("one_propensity_0.75", 0.75, 20), ("one_propensity_0.90", 0.90, 10), ("one_propensity_no_genes", 0.0, 10)]


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -35.0, 35.0)))


def class_probs(eta):
    q = sigmoid(eta)
    p_none = (1.0 - q) ** N_ANIMALS
    p_stable = q ** N_ANIMALS + N_ANIMALS * q ** (N_ANIMALS - 1) * (1.0 - q)
    return p_stable, 1.0 - p_none - p_stable


def fit_beta_offset(b, extra, n_s, n_v):
    """beta and offset that give the expected class sizes. `extra` is the rest of the propensity."""
    def resid(x):
        ps, pv = class_probs(x[1] + x[0] * b + extra)
        return [(ps.sum() - n_s) / len(b), (pv.sum() - n_v) / len(b)]
    sol = least_squares(resid, x0=[3.0, -3.0], bounds=([0.0, -60.0], [60.0, 60.0]))
    return float(sol.x[0]), float(sol.x[1]), float(np.abs(sol.fun).max())


def simulate(pairs, zmat, sizes, c, sigma, rng):
    n_s, n_v, n_other = sizes
    n = len(pairs)
    b = R._zs(pairs["f_log_area"].values)
    g = R._planted(pairs, zmat, "dense", rng)
    u = rng.standard_normal(n)
    cls = np.array(["N"] * n, dtype=object)
    other = rng.choice(n, size=n_other, replace=False)
    free = np.ones(n, bool)
    free[other] = False
    beta, offset, err = fit_beta_offset(b[free], c * g[free] + sigma * u[free], n_s, n_v)
    known = offset + beta * b + c * g
    k = rng.binomial(N_ANIMALS, sigmoid(known + sigma * u))
    cls[k >= N_ANIMALS - 1] = "S"
    cls[(k >= 1) & (k < N_ANIMALS - 1)] = "V"
    cls[other] = "D"
    cls = cls.astype(str)
    info = {"beta": beta, "offset": offset, "sigma": sigma, "calibration_error": err,
            "n_S": int((cls == "S").sum()), "n_V": int((cls == "V").sum()), "n_N": int((cls == "N").sum())}
    for cc in ("S", "V"):
        sel = (cls == cc) | (cls == "N")
        pos = (cls[sel] == cc).astype(float)
        a_area = M.weighted_auc(b[sel], pos)
        a_full = M.weighted_auc(known[sel], pos)
        info[f"area_auc_{cc}"] = a_area
        info[f"oracle_auc_{cc}"] = a_full
        info[f"oracle_rg_{cc}"] = (a_full - a_area) / (1.0 - a_area) if a_area < 1.0 else 0.0
    return cls, info


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    ctx = R.build_context("dev")   # real classes are not used at all
    pairs, tg = ctx["pairs"], ctx["type_group"]
    prim = json.loads((R.ROOT / "results/test/primary.json").read_text())
    zmat = R.gene_matrix(ctx["z"], ctx["var_order"], "all", ctx["paths"])
    ca = prim["class_counts_all"]
    sizes = (int(ca["S"]), int(ca["V"]), int(sum(v for k, v in ca.items() if k not in ("S", "V", "N"))))
    mask = pairs["confirmatory"].values

    dev = json.loads((R.ROOT / "results/dev/dev_summary.json").read_text())
    target_area_auc = dev["sim_targets"]["auc_S_base"]

    def mean_info(key, c, sigma, reps=8):
        return float(np.mean([simulate(pairs, zmat, sizes, c, sigma, np.random.default_rng([r, 31]))[1][key] for r in range(reps)]))

    def sigma_for(c):
        # the area-only AUC falls as sigma grows, so the search runs on its negative
        return R._calibrate(lambda x: -mean_info("area_auc_S", c, x), -target_area_auc, 0.0, 30.0, iters=12)

    strength, sets = {}, []
    for name, target, n_sets in PLAN:
        c = 0.0 if target == 0 else R._calibrate(lambda x: mean_info("oracle_rg_S", x, sigma_for(x)), target, 0.0, 30.0, iters=12)
        sigma = sigma_for(c)
        strength[name] = {"c": c, "sigma": sigma}
        for k in range(n_sets):
            cls, info = simulate(pairs, zmat, sizes, c, sigma, np.random.default_rng([k, 613, len(sets)]))
            sets.append({"condition": name, "k": k, "cls": cls, "info": info})
        print(name, "c", round(c, 3), "sigma", round(sigma, 3), "example", json.dumps(sets[-1]["info"]), flush=True)
    tasks = []
    for sid, st in enumerate(sets):
        tasks.append((sid, st["cls"], ("S", "V"), True, None, [0, 1], "area", "all", "all"))
        tasks += [(sid, st["cls"], ("S", "V"), True, 1000 + s, [0, 1], "area", "all", "all") for s in range(39)]
    true, shuf, t0 = {}, {}, time.time()
    with R.make_pool("dev", workers) as pool:
        for done, (sid, perm_seed, out, _) in enumerate(pool.imap_unordered(R._score_task, tasks, chunksize=2), 1):
            if perm_seed is None:
                true[sid] = out
            else:
                shuf.setdefault(sid, {})[perm_seed] = out
            if done % 200 == 0:
                print(done, "of", len(tasks), "fits,", round(time.time() - t0), "s", flush=True)
    rows = []
    for sid, st in enumerate(sets):
        sh = {c: np.array([shuf[sid][s][c] for s in sorted(shuf[sid])]) for c in ("S", "V")}
        res = R.analyse(true[sid], sh, st["cls"], mask, pairs, tg, 300, 7000 + sid)
        verdict = M.decide(res["point"], res["intervals"], res["p"]["S"])
        rows.append({"condition": st["condition"], "k": st["k"], **st["info"], "point": res["point"],
                     "D_interval": res["intervals"]["D"], "p_S": res["p"]["S"], "p_V": res["p"]["V"], **verdict})
    out = {"label": "POST HOC. Simulated classes from one propensity. Written and run after the test had been read",
           "record": R.run_record(), "sizes_S_V_other": list(sizes), "n_animals": N_ANIMALS, "target_area_auc_S": target_area_auc, "strength": strength,
           "sets": rows, "summary": {}}
    for name, _, _ in PLAN:
        rs = [r for r in rows if r["condition"] == name]
        mean = lambda f: float(np.mean([f(r) for r in rs]))  # noqa: E731
        out["summary"][name] = {
            "n": len(rs), "mean_beta": mean(lambda r: r["beta"]), "sigma": rs[0]["sigma"],
            "mean_n_S": mean(lambda r: r["n_S"]), "mean_n_V": mean(lambda r: r["n_V"]),
            "mean_area_auc_S": mean(lambda r: r["area_auc_S"]), "mean_area_auc_V": mean(lambda r: r["area_auc_V"]),
            "mean_oracle_auc_S": mean(lambda r: r["oracle_auc_S"]), "mean_oracle_auc_V": mean(lambda r: r["oracle_auc_V"]),
            "mean_oracle_rg_S": mean(lambda r: r["oracle_rg_S"]), "mean_oracle_rg_V": mean(lambda r: r["oracle_rg_V"]),
            "mean_auc_ref_S": mean(lambda r: r["point"]["auc_ref_S"]), "mean_auc_ref_V": mean(lambda r: r["point"]["auc_ref_V"]),
            "mean_gain_S": mean(lambda r: r["point"]["gain_S"]), "mean_gain_V": mean(lambda r: r["point"]["gain_V"]),
            "mean_rg_S": mean(lambda r: r["point"]["rg_S"]), "mean_rg_V": mean(lambda r: r["point"]["rg_V"]),
            "mean_D": mean(lambda r: r["point"]["D"]), "n_D_positive": int(sum(r["point"]["D"] > 0 for r in rs)),
            "n_p_S_at_most_0.05": int(sum(r["p_S"] <= 0.05 for r in rs)),
            "n_p_V_at_most_0.05": int(sum(r["p_V"] <= 0.05 for r in rs)),
            "n_D_interval_above_0": int(sum(r["D_interval"][0] > 0 for r in rs)),
            "n_D_interval_below_0": int(sum(r["D_interval"][1] < 0 for r in rs)),
            "n_H1_supported": int(sum(r["H1"] == "supported" for r in rs)),
            "n_H2_supported": int(sum(r["H2"] == "supported" for r in rs)),
        }
    R.jdump(out, R.ROOT / "results/posthoc/propensity_sim.json")
    print(json.dumps(out["summary"], indent=1))
    print("seconds", round(time.time() - t0))


if __name__ == "__main__":
    main()
