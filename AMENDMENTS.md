# Amendments to the C4 protocol

Each entry is dated and says what changed and why. `PROTOCOL.md` itself is not edited after its Stage A freeze.

## Amendment 1. The reference model and the measure (29 November 2026, 00:08)

**A correction, 29 November 2026.** The heading first gave the time as "about 04:30". The file was written at 00:08. Nothing else in this entry was changed.

**When in the study.** During development, before the Stage B freeze. No wiring class of any pair with a test type had been read. Gate G3 passed before and after the change. The owner has not read this amendment.

**What the development runs showed.** These numbers are tuning on the 762 development pairs, not results.

1. In the first development run (`results/dev/before-amendment-1/dev_summary.json`) the baseline model already reached an AUC of 0.967 for stable against none and 0.824 for variable against none. A plain gain in AUC therefore has almost no room for stable pairs and much more for variable pairs. The measure D of the protocol would have leaned against the hunch for that reason alone.
2. In the same run the gene model gained 0.005 for stable and 0.029 for variable pairs. With expression shuffled between types of the same cell class it gained 0.006 and 0.022. So most of the gain did not need the true expression. The gene kernel has one term per type on each side of a pair, which lets the model learn the habits of the partner type it has already seen, whatever profile that type carries.
3. A second run added a type-identity term to the baseline and measured the gain inside tenths of the baseline score. The shuffled model still gained most of what the true model gained for variable pairs. That run's output file was overwritten by the next run, so its numbers are not quoted here.

**What changes.** The comparison is now between the gene model with the true expression profiles and the same model with the profiles shuffled between neuron types of the same cell class. Everything the model can learn without the true profiles is in both, so it cancels.

### Replaces section 2, hypotheses and rules

- **A_c.** The AUC of the gene model for contrast c, where c is S against N or V against N, on the confirmatory pairs.
- **Reference.** The mean of A_c over K shuffles of the profiles.
- **Gain_c.** A_c with the true profiles minus the reference.
- **Relative gain RG_c.** Gain_c divided by one minus the reference. It is the share of the remaining ordering errors that the true profiles remove. It puts the two contrasts on one scale although their references differ.
- **D.** RG_S − RG_V.

- **H1. The true profiles help to predict stable wiring.** Supported if the one-sided permutation p-value of A_S is at most 0.05. The p-value is one plus the number of shuffles whose A_S is at least the true one, divided by K plus one.
- **H2, the main hypothesis.** D > 0. Supported if the 95% interval of D lies above 0, contradicted if it lies below 0, otherwise undecided.
- **H3. The true profiles do not help to predict variable wiring.** Supported if the 95% interval of RG_V includes 0 and its upper limit is below half the estimate of RG_S. Otherwise not established.
- **Order.** As before, H2 and H3 are tested only if H1 is supported.
- **Intervals.** Sibling groups of types are resampled 2,000 times as in the protocol. In each resample the true AUC, the reference over all K shuffles, the gains and D are recomputed from the stored pair scores.

### Replaces section 5, model and held-out types

- **Baseline kernel.** As in the protocol, with a third term added. The term is one half for two pairs that share their presynaptic type plus one half for two pairs that share their postsynaptic type. The baseline kernel is the mean of the three terms plus a constant.
- **Gene model.** Unchanged. Baseline kernel plus γ times the gene kernel.
- **Settings.** γ and λ are no longer tuned inside the test. They are chosen once in development, for each contrast, as the pair with the highest AUC over the grid of the protocol on the development pairs, with 5 folds and 5 repeats. Ties go to the smaller γ and the larger λ. They are fixed at the freeze and used for the true and the shuffled profiles alike.
- **Folds.** 5 folds over sibling groups, 5 repeats with seeds 0 to 4, in place of 20 repeats. The same folds and the same matching draws are used for the true and the shuffled profiles.
- **Shuffles.** K = 200 in the primary analysis and K = 100 in each secondary analysis.
- **Baseline model.** It is still fitted, with its own λ from development, and its AUC is reported with an interval. It no longer enters the hypotheses.

### Replaces the sizes of gates G5 and G6

- Simulated classes follow contact area with a strength that reproduces the baseline model's development AUC for each class.
- **G5.** 12 simulated sets with no gene effect. H1 is declared supported in at most 1 and H2 in at most 1.
- **G6.** 12 simulated sets with a planted gene rule in the "specified" class that removes half of the ordering errors left by contact area. The rule is built from the five leading principal components of expression, which the gene kernel can represent. H1 and H2 are each declared supported in at least 10. The fallback of the protocol stays.
- **Reported without a gate.** 8 sets with the same kind of rule at a quarter of the errors, and 8 sets with a sparse rule of ten single-gene products at half of the errors. The sparse rule shows what the design cannot see.
- Simulations use 2 repeats, 39 shuffles and 300 resamples.
- The protocol asked for at least 20 sets per condition. The numbers are lower to fit the night. This is stated in the report.

### Replaces section 7, secondary analyses

All use the relative gain against shuffled profiles, on the confirmatory pairs, with K = 100 and 1,000 resamples.

1. **Baseline without contact areas.** The three area features are dropped from the baseline kernel. Contact area may itself follow from synapses, so this is the less strict control.
2. **Gene sets.** Adhesion molecules, homeobox genes, GPCRs, nuclear hormone receptors and innexins, each in place of the full gene set. The 100 random gene sets of the protocol are dropped, because the shuffle reference already calibrates each set.
3. **Transfer.** The model trained on stable against none, scored on variable against none.
4. **How many animals.** The mean of the true-profile score minus the mean shuffled-profile score of the stable model, by the number of datasets in which the pair has a synapse.
5. **Developmentally dynamic pairs** against none, without matching.
6. **Without matching.**
7. **Weak stable connections**, as defined in the protocol.
8. **Taylor's wiring** as the positive class, without matching.

The split by held-out regime and the separate permutation analysis of the protocol are dropped. The first is no longer needed once type identity is in both models, and the second is now the primary analysis.

### Unchanged

The data, the units, the type universe, the pair universe, the wiring classes, the split into development and test types, the matching of the two contrasts, the stopping rules and the freeze.

## Amendment 2. Changes after the independent review (29 November 2026, 00:55)

**When in the study.** During development, after a separate reviewer had read the protocol, Amendment 1 and the code, and before the Stage B freeze. No wiring class of any pair with a test type had been read. The owner has not read this amendment. The review and the answer to each finding are in `REVIEW-before-freeze.md`.

1. **Settings are tuned for every assignment of profiles.** Amendment 1 chose γ and λ once, with the true profiles, and used them for the shuffles too. That gave the true profiles a small head start. Now γ and λ are chosen afresh for the true profiles and for each shuffle, in the same way, on the development pairs only, with 5 folds and 2 repeats (seeds 100 and 101). The permutation test is exact again.
2. **Tuning uses the same kernels as the test.** The kernels are built over the whole pair universe and the development block is cut from them. Before, the width and scaling were set on the development pairs alone.
3. **The grid.** γ is chosen from 0.03, 0.1, 0.3, 1 and 3. λ is chosen from 10^−5 to 10 in steps of ten. The grid was extended downwards twice in development, because choices sat at its lower edge. With the true profiles the stable model still chooses the smallest λ. The grid is not extended further.
4. **Folds.** Inside any set of pairs, the folds are dealt over the sibling groups that occur in it.
5. **The baseline model's λ** is still chosen once in development and fixed, because it has no profiles to shuffle.
6. **Simulated controls.** The sets per condition are back to the 20 the protocol asked for.
   - **G5.** 20 sets with no gene effect. H1 supported in at most 2, and H2 in at most 2.
   - **G5b, new.** 20 sets with a gene rule planted in both classes, with the same true relative gain of 0.5 in each. This is the null of H2. H2 supported in at most 2.
   - **G6.** 20 sets with the rule in the "specified" class only, at 0.5. H1 and H2 each supported in at least 16.
   - **Reported without a gate.** 10 sets at 0.25 and 10 sets with the sparse rule at 0.5.
7. **Two commands.** `test` runs the primary analysis once and writes its verdict file last. `secondary` runs the secondary analyses afterwards and can be run again for any that are missing. Neither overwrites a result.
8. **Added to the outputs.**
   - The plain gains in AUC, beside the relative gains.
   - The primary statistics on pairs of two test types, where no development type is involved.
   - The primary analysis exactly as frozen at Stage A (`code/c4/stage_a.py`), run on the test material for the record. The verdicts follow the amendments.
9. **The transfer analysis** reuses the 200 shuffles of the primary run.
10. **Gate G2b, new.** The synapse table reads as expected on development rows: the dataset names are the eight expected ones, and every classified development pair has at least one synapse.

**Development outcome fixed at the freeze.** The primary gene set is the full gene set. The Taylor matrix has presynaptic types in its rows.

## Amendment 3. The power gate failed and the fallback is taken (29 November 2026, 08:59)

**When in the study.** After the simulated controls and before the Stage B freeze. No wiring class of any pair with a test type had been read. The owner was asked this morning whether to run the test as designed or to hold it, and chose to run it. The owner has still not read the protocol or the amendments.

**What the simulated controls showed.** The numbers are in `results/dev/simulation.json`.

| Gate | Condition | Rule | Outcome |
| --- | --- | --- | --- |
| G5 | No gene effect, 20 sets | H1 and H2 each supported in at most 2 | H1 in 1, H2 in 0. Passed |
| G5b | The same effect in both classes, 20 sets | H2 supported in at most 2 | H2 in 0. Passed |
| G6 | An effect in the "specified" class only, 20 sets | H1 and H2 each supported in at least 16 | H1 in 15, H2 in 4. Failed |

Without a gate, the weaker rule gave H1 in 3 of 10 sets and H2 in 0. The sparse rule gave H1 in 3 of 10 and H2 in 0.

In the G6 sets the planted rule removed 0.53 of the ordering errors when it was known exactly. The model recovered a relative gain of 0.072 on average. The reference AUC for the "specified" class was 0.982, so few pairs are left for the gene profiles to explain.

1. **The fallback of the protocol is taken.** Gate G6 has a stated fallback in section 6 of the protocol. The test runs. The report states how large an effect the design detects. H3 is reported as a description only, whatever the verdict file says.
2. **A D below zero is not read as evidence against the hunch.** In the G5b sets the true D was zero. The estimate still leaned negative, with a mean of -0.091. Its interval lay below zero in 5 of 20 sets, and the rule of Amendment 1 declared H2 contradicted in 4. The model recovers a smaller share of a planted effect for the class that contact area already predicts well. So if the verdict file says "contradicted", the report words it as "not supported" and gives this reason. The rule for "supported" is unchanged, and the lean makes it stricter. The code is not changed.
3. **A logistic model was tried on simulated labels and dropped.** `code/explore_power.py` fits a kernel logistic baseline and then takes Newton steps with the gene kernel added. On the gate run's own sets it recovered less of the planted effect for the "specified" class than the frozen model, in 8 of 8 sets with one way of choosing settings and in 8 of 8 with another (`results/dev/power-explore/`). The frozen model is kept as it is. This exploration read no real wiring class.
4. **More simulated conditions for the report.** `code/sim_extra.py` runs the frozen pipeline, unchanged, on the "specified"-only rule at strengths 0.75 and 0.90, with 20 sets each. It also scores ten of the null sets with the baseline that leaves out the contact areas, to show how secondary analysis 1 behaves when there is no gene effect. These were still running at the freeze. Their output, `results/dev/simulation_extra.json`, changes nothing in the test, and its digest is added to `FROZEN.md` when it exists.
5. **Gates G1 to G4 were run again** with the final code on 29 November and passed. The output is the same as before apart from the run record.

**Unchanged.** Everything else in the protocol and in Amendments 1 and 2.
