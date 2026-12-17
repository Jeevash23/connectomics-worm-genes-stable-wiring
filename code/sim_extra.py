"""Extra simulated controls after gate G6 failed (29 November 2026). Simulated labels only.

The protocol's fallback asks the report to state the smallest effect the design detects. This runs
the frozen pipeline of Amendments 1 and 2, unchanged, on more simulated conditions:

  s_only_0.75, s_only_0.90   a gene rule in the "specified" class only, at larger strengths
  null_noarea                the gate run's first ten null sets, scored with the baseline that
                             leaves out the contact areas (secondary analysis 1)

  python -I code/sim_extra.py [workers]

Writes results/dev/simulation_extra.json. It does not touch results/dev/simulation.json.
"""
import json
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import run_stage as R  # noqa: E402
from c4 import model as M  # noqa: E402


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    ctx = R.build_context("dev")
    pairs, tg = ctx["pairs"], ctx["type_group"]
    gate = json.loads((R.ROOT / "results/dev/simulation.json").read_text())
    which = gate["primary_gene_set"]
    zmat = R.gene_matrix(ctx["z"], ctx["var_order"], which, ctx["paths"])
    sizes = tuple(gate["sizes_S_V_other"])
    beta_s, beta_v = gate["beta_s"], gate["beta_v"]
    mask = pairs["confirmatory"].values

    def mean_info(key, cs, tag, reps=8):
        return float(np.mean([R.simulate_classes(pairs, zmat, sizes, beta_s, beta_v, cs, 0.0, "dense",
                                                 np.random.default_rng([r, tag]))[1][key] for r in range(reps)]))

    strength, sets = {}, []
    for name, target in (("s_only_0.75", 0.75), ("s_only_0.90", 0.90)):
        c_s = R._calibrate(lambda x: mean_info("oracle_rg_S", x, 9), target, 0.0, 60.0)
        strength[name] = {"c_s": c_s, "c_v": 0.0}
        for k in range(20):
            rng = np.random.default_rng([k, 977, 1000 + len(sets)])
            cls, info = R.simulate_classes(pairs, zmat, sizes, beta_s, beta_v, c_s, 0.0, "dense", rng)
            sets.append({"condition": name, "k": k, "cls": cls, "info": info, "variant": "area"})
    old = {(r["condition"], r["k"]): r for r in gate["sets"]}
    for k in range(10):
        cls, info = R.simulate_classes(pairs, zmat, sizes, beta_s, beta_v, 0.0, 0.0, "dense",
                                       np.random.default_rng([k, 977, k]))
        assert abs(info["area_auc_S"] - old["null", k]["area_auc_S"]) < 1e-12, "not the gate run's null set"
        sets.append({"condition": "null_noarea", "k": k, "cls": cls, "info": info, "variant": "noarea"})
    tasks = []
    for sid, st in enumerate(sets):
        tasks.append((sid, st["cls"], ("S", "V"), True, None, [0, 1], st["variant"], which, "all"))
        tasks += [(sid, st["cls"], ("S", "V"), True, 1000 + s, [0, 1], st["variant"], which, "all") for s in range(39)]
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
        res = R.analyse(true[sid], sh, st["cls"], mask, pairs, tg, 300, 5000 + sid)
        verdict = M.decide(res["point"], res["intervals"], res["p"]["S"])
        rows.append({"condition": st["condition"], "k": st["k"], **st["info"], "point": res["point"],
                     "D_interval": res["intervals"]["D"], "p_S": res["p"]["S"], "p_V": res["p"]["V"], **verdict})
    out = {"record": R.run_record(), "label": "extra simulated classes on real features, after gate G6 failed",
           "primary_gene_set": which, "strength": strength, "sets": rows, "summary": {}}
    for name in ("s_only_0.75", "s_only_0.90", "null_noarea"):
        rs = [r for r in rows if r["condition"] == name]
        mean = lambda f: float(np.mean([f(r) for r in rs]))  # noqa: E731
        out["summary"][name] = {
            "n": len(rs), "mean_oracle_rg_S": mean(lambda r: r["oracle_rg_S"]), "mean_oracle_rg_V": mean(lambda r: r["oracle_rg_V"]),
            "mean_rg_S": mean(lambda r: r["point"]["rg_S"]), "mean_rg_V": mean(lambda r: r["point"]["rg_V"]),
            "mean_gain_S": mean(lambda r: r["point"]["gain_S"]), "mean_gain_V": mean(lambda r: r["point"]["gain_V"]),
            "mean_D": mean(lambda r: r["point"]["D"]),
            "mean_auc_ref_S": mean(lambda r: r["point"]["auc_ref_S"]), "mean_auc_ref_V": mean(lambda r: r["point"]["auc_ref_V"]),
            "n_p_S_at_most_0.05": int(sum(r["p_S"] <= 0.05 for r in rs)),
            "n_p_V_at_most_0.05": int(sum(r["p_V"] <= 0.05 for r in rs)),
            "n_D_interval_above_0": int(sum(r["D_interval"][0] > 0 for r in rs)),
            "n_D_interval_below_0": int(sum(r["D_interval"][1] < 0 for r in rs)),
            "n_H1_supported": int(sum(r["H1"] == "supported" for r in rs)),
            "n_H2_supported": int(sum(r["H2"] == "supported" for r in rs)),
            "n_H2_contradicted": int(sum(r["H2"] == "contradicted" for r in rs)),
        }
    R.jdump(out, R.ROOT / "results/dev/simulation_extra.json")
    print(json.dumps(out["summary"], indent=1))
    print("seconds", round(time.time() - t0))


if __name__ == "__main__":
    main()
