# History of the study

A short dated record of the freezes, the test and the checks, written for this release from `FROZEN.md`, `AMENDMENTS.md` and `DECISIONS.md`. Times are local clock times, as in those files.

## 28 November 2026

- **Inputs.** Fetched at pinned commits (`data/raw/MANIFEST.json`).
- **Stage A freeze, 23:53.** The protocol, the input manifest and the fetch script, before any wiring class was read.

## 29 November 2026

- **Amendment 1, 00:08.** The first development run showed that the gene model's gain did not need the true expression profiles. The comparison became true profiles against shuffled profiles. No class of a held-back pair had been read.
- **Review before the freeze.** A separate reviewer read the protocol, Amendment 1, the code and the development outputs. It found no leak and raised three blockers (`REVIEW-before-freeze.md`).
- **Amendment 2, 00:55.** The answers to the review. Every shuffle is now tuned like the true profiles, and gate G5b tests the null of the main hypothesis.
- **Simulated controls.** Gates G5 and G5b passed. G6, the power gate, failed. They finished at 01:27.
- **Amendment 3, 08:59.** The author chose to run the test as designed, and the protocol's fallback for G6 was taken.
- **Stage B freeze, 09:00.** Code, split, gate outputs and the choices made in development.
- **The test, 09:01 to 09:12.** Run once on a MacBook Air from a copy of the frozen folder. The outputs were set read-only (`results/test/`).
- **Secondary analyses, 09:13 to 10:16.** From the same copy (`results/test/secondary.json`, `results/test/stage_a_primary.json`).
- **Extra simulated controls, finished 09:41.** Simulated classes only. They change nothing in the test (`results/dev/simulation_extra.json`).
- **Checks.** A separate checker recomputed the headline numbers from the saved scores (`results/recheck/`). The test was reproduced on a second machine (`results/reproduction-laptop/`).
- **Post hoc analyses.** Fixed settings, one held-back type or two, the one-propensity simulation, a table of scales and a count of animals per connection (`results/posthoc/`).
- **Review of the report.** Twelve findings, all answered (`REVIEW-of-report.md`). The report was corrected.
- **Exploratory look, from about 12:00.** Contact, chance and age on single cells, with the questions written into the script before it ran (`code/explore_laws.py`, then `code/explore_laws_checks.py`). Not a test.
- **A limit added to the report.** The authors' classes are partly defined by connection strength. This was noticed when their script was read again after the test.

## 22 December 2026

- **`report.pdf` corrected, release v1.1.** Corrections of wording and missing method details after a fresh reading. No result, test or verdict changed, and `REPORT.md` is unchanged. The main ones follow.
  - The PDF of 18 December had said that no model saw any pair with a pair's held-back type. Each score comes from a model that had seen no pair of at least one of the two types. `REPORT.md` was right.
  - The three hypotheses are stated in words, and the summary names two findings that weaken the main contrast.
  - Without contact areas the gains are larger in plain AUC only, not on the relative scale.
  - The model, the folds, the matching, the settings and the three amendments are described, and four earlier studies are cited.
