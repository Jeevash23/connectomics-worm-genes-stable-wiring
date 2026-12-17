# Frozen record of C4

## Stage A. Protocol frozen before any wiring class was read

- **When.** 28 November 2026, 23:53 +0530
- **By.** The hub, on the owner's instruction to run the study overnight. The owner has not read the protocol.
- **What had been looked at.** File layouts, column names, the names of the classes and their totals in the authors' table, and the list of neuron types. No row of any wiring table.

| File | SHA-256 |
| --- | --- |
| `PROTOCOL.md` | `6ec91af956b13edb34e206488637c166804a6b956950d44d683ee224658752d1` |
| `data/raw/MANIFEST.json` | `7dc5decd0b9a26b850d0de7bdf1f85fff965d38782dd22aa95de2e7d396927ea` |
| `code/fetch_data.py` | `a4516921d5de9a32a7a7fedb5b0c51eb30e3d304fbe3dd391296bb0c3f98fff5` |

Stage B, the freeze of code, split and gate outputs before the test, is added below when the gates have passed.

## Stage B. Code, split, gate outputs and choices frozen before the test

- **When.** 29 November 2026, 09:00 +0530
- **By.** The hub. Gate G6 had failed, and the owner was asked this morning whether to run the test as designed or to hold it. The owner chose to run it. The owner has not read the protocol or the amendments.
- **What had been looked at.** The wiring classes of the 762 development pairs, which have no test neuron type. No wiring class of any of the 2,542 confirmatory pairs. Gate G3 checks this and passed again today.
- **Gates.** G1, G2, G2b, G3 and G4 passed (run again today with the final code). G5 and G5b passed. G6 failed and its fallback is taken, as set out in Amendment 3. G7, the development run, is done.
- **Choices fixed here.** The primary gene set is the full gene set. The baseline model's λ is 0.0001 for stable and 0.001 for variable pairs. The Taylor matrix has presynaptic types in its rows. They are in `results/dev/frozen_choices.json`.
- **The test.** `./run_on_mac.sh test 3` on the MacBook Air, once, from a copy of this folder. Then `secondary`.
- **Not yet in the table.** `results/dev/simulation_extra.json` was still being produced. Its digest is added below when it exists. It changes nothing in the test.

| File | SHA-256 |
| --- | --- |
| `PROTOCOL.md` | `6ec91af956b13edb34e206488637c166804a6b956950d44d683ee224658752d1` |
| `AMENDMENTS.md` | `68edd69c4aa6116443197beb7c2a3f2fdf52d94297db3b1e52360166d3dfae34` |
| `REVIEW-before-freeze.md` | `764b7ea33342d8df79ea79384543d24e5e0b3e99aa98760d0f018e36b91968a1` |
| `requirements.txt` | `8fd7785fbdfba7ff878471f7f31a56d85316f2da28259389e34867df3b7ab181` |
| `run_on_mac.sh` | `9f25bf54cfeae00bf9d696cd42d607a3d8faa09918903451dc891be34e68b272` |
| `data/raw/MANIFEST.json` | `7dc5decd0b9a26b850d0de7bdf1f85fff965d38782dd22aa95de2e7d396927ea` |
| `data/derived/types.tsv` | `4ffd642cd12aab7359d2765845e0df720b05989c081d39256835b08688dbd182` |
| `data/derived/pairs_features.tsv` | `0ce2e2befbff93f547c28dfb6852b6e5babac2222c76509502bb87457f87def2` |
| `results/dev/selfcheck.json` | `461db0da08d8bdb5fe49f82532a40343244f1c446cef23a40a38dd0b79278b89` |
| `results/dev/dev_summary.json` | `ce9cff19538d20746c64798b58958c39d979fa4d4cab777246c9f54de77f648e` |
| `results/dev/simulation.json` | `6fd96cb744902ac494ad880a1d3844da960e180a131424a902c755b0ddc75081` |
| `results/dev/frozen_choices.json` | `9b6d20467bf67617ef5ce1cdb70992ab1f17aa2425b13b035a1d5dfff548fa8b` |
| `code/c4/__init__.py` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `code/c4/data.py` | `80bac41baccc23278979fe3ee21886616a8cde3aea45974a0235f985a5e7eff1` |
| `code/c4/model.py` | `c38c12519d05fe22d218ae5daa78472763870f12cbea20b8b212c9198db4779a` |
| `code/c4/stage_a.py` | `5486323568ac26e416db29c4151f065ec95d5abcb7b54cd237482fe048326aa0` |
| `code/explore_power.py` | `e258493974cf95ce1bc0fc761915c26a38fd99b5b9dbeb41694e0801d6e1d3f9` |
| `code/fetch_data.py` | `a4516921d5de9a32a7a7fedb5b0c51eb30e3d304fbe3dd391296bb0c3f98fff5` |
| `code/make_report.py` | `8d55d5612962e8a1af8cd28a01ad452f1b2f995312ac97b5d0a5212fa328ae4c` |
| `code/run_stage.py` | `fe6d8e57f76d3637120b6942fbe316c0821e1af13827d35a93e55e48c064455b` |
| `code/sim_extra.py` | `74bb74e96f7695c2ac3995aabc49c406bb0ca2048f59b6813bcc11f8d9526553` |

## The test. Outputs as they came back

- **When.** 29 November 2026, 09:01 to 09:12 +0530, on the MacBook Air (job `c4-test`), from a copy of the frozen folder whose digests matched the table above before and after the run.
- **Once.** The three files below were copied into `results/test/` and set read-only. The log is `logs/test-mac.log`.

| File | SHA-256 |
| --- | --- |
| `results/test/primary.json` | `a7e459bc2fbd8fb0d04b8b059d9482c7158a6be30cbd40921dd2648e3d06e565` |
| `results/test/pair_scores.tsv` | `3d873fc96f7768f642325f14912f8e8200290ce0a8e421d5288d903d9106dcd3` |
| `results/test/shuffle_scores.npz` | `ad618cf86b81fe4304d27ee99d5af856c2fb154ede5b471aa58e5af15dbbe753` |

## Added after the freeze

- **The extra simulated controls** finished at 09:41 on 29 November, while the test's outputs were already back. They use simulated classes only.

| File | SHA-256 |
| --- | --- |
| `results/dev/simulation_extra.json` | `48b6b5da6f6aa5704c53efdab52b96aee397211e6ffe98db37f368853bd3d270` |

- **The secondary analyses** ran on the MacBook Air from 09:13 to 10:16 on 29 November (job `c4-secondary`), from the same copy as the test. The log is `logs/secondary-mac.log`. Both files are read-only.

| File | SHA-256 |
| --- | --- |
| `results/test/secondary.json` | `7fcb3fa9d80b913eadec868c9be4e3a556868a7b80db814b58f00cfddd446777` |
| `results/test/stage_a_primary.json` | `1932d1497ac32d3d9f5412779345aa0f73662279dd34cf95ab377fbcaff54df4` |
