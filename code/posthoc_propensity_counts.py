"""POST HOC. How many animals have the synapse: the worm against the one-propensity simulation.

The one-propensity simulation of posthoc_propensity_sim.py did not save its counts. This draws the
same simulated sets again (same seeds and strengths) and keeps, for every pair, the number of the
eight animals with the synapse. Nothing is fitted. Pairs of class D, real or simulated, are left out.

  python -I code/posthoc_propensity_counts.py

Writes results/posthoc/propensity_counts.json.
"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import posthoc_propensity_sim as P  # noqa: E402

R = P.R


def draw_counts(pairs, zmat, sizes, c, sigma, rng):
    """The same draws, in the same order, as posthoc_propensity_sim.simulate. Returns the classes and the counts."""
    n_s, n_v, n_other = sizes
    n = len(pairs)
    b = R._zs(pairs["f_log_area"].values)
    g = R._planted(pairs, zmat, "dense", rng)
    u = rng.standard_normal(n)
    other = rng.choice(n, size=n_other, replace=False)
    free = np.ones(n, bool)
    free[other] = False
    beta, offset, _ = P.fit_beta_offset(b[free], c * g[free] + sigma * u[free], n_s, n_v)
    k = rng.binomial(P.N_ANIMALS, P.sigmoid(offset + beta * b + c * g + sigma * u))
    cls = np.where(k >= P.N_ANIMALS - 1, "S", np.where(k >= 1, "V", "N")).astype(object)
    cls[other] = "D"
    return cls.astype(str), k, free


def main():
    ctx = R.build_context("dev")
    pairs = ctx["pairs"]
    zmat = R.gene_matrix(ctx["z"], ctx["var_order"], "all", ctx["paths"])
    sim = json.loads((R.ROOT / "results/posthoc/propensity_sim.json").read_text())
    sizes = tuple(sim["sizes_S_V_other"])
    real = pd.read_csv(R.ROOT / "results/test/pair_scores.tsv", sep="\t")
    keep = real["wclass"].isin(["S", "V", "N"]).values
    real_counts = np.bincount(real.loc[keep, "n_present"].values.astype(int), minlength=9)[:9]
    out = {"label": "POST HOC. Number of animals with the synapse, pairs of class S, V or N",
           "real": {"n_pairs": int(keep.sum()), "counts_0_to_8": real_counts.tolist(),
                    "share_of_wired_pairs_in_1_to_3_animals": float(real_counts[1:4].sum() / real_counts[1:].sum()),
                    "share_of_wired_pairs_in_4_to_6_animals": float(real_counts[4:7].sum() / real_counts[1:].sum()),
                    "share_of_wired_pairs_in_7_or_8_animals": float(real_counts[7:].sum() / real_counts[1:].sum())},
           "simulated": {}}
    sid = 0
    for name, _, n_sets in P.PLAN:
        st = sim["strength"][name]
        tot = np.zeros(9)
        for k in range(n_sets):
            cls, cnt, free = draw_counts(pairs, zmat, sizes, st["c"], st["sigma"], np.random.default_rng([k, 613, sid]))
            row = [r for r in sim["sets"] if r["condition"] == name and r["k"] == k][0]
            assert int((cls == "S").sum()) == row["n_S"] and int((cls == "V").sum()) == row["n_V"], "not the same simulated set"
            tot += np.bincount(cnt[free], minlength=9)[:9]
            sid += 1
        mean = tot / n_sets
        out["simulated"][name] = {"n_sets": n_sets, "mean_counts_0_to_8": [round(float(x), 1) for x in mean],
                                  "share_of_wired_pairs_in_1_to_3_animals": float(mean[1:4].sum() / mean[1:].sum()),
                                  "share_of_wired_pairs_in_4_to_6_animals": float(mean[4:7].sum() / mean[1:].sum()),
                                  "share_of_wired_pairs_in_7_or_8_animals": float(mean[7:].sum() / mean[1:].sum())}
    (R.ROOT / "results/posthoc/propensity_counts.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
