# C4 protocol. Do genes write the stable wiring of the worm and leave the rest to chance?

Study C4 of area 08. Written by the hub in the night of 28 to 29 November 2026, on the owner's instruction to run the study while they were away and to take the needed choices. Written before any wiring label was read. Only file layouts, column names, class names and the published class totals had been looked at. The label for everything run under this protocol is **prospective**. The owner has not read this protocol. It is open to their review.

Novelty and prior work are in `../_research-2026-11-28/NOVELTY.md` and `GAPS.md`.

## 1. Background

Witvliet et al. 2021 reconstructed the brains of eight isogenic worms from birth to adulthood and sorted each connection as stable, developmentally dynamic or variable. Taylor et al. 2021 measured gene expression in every neuron type and related adhesion genes to synapses among neurons that touch, after keeping only connections preserved across animals. The same group did so again for the first larval stage in 2025. Nobody found has asked what the genes say about the variable connections.

The worms are isogenic, so a connection that differs between them cannot come from a difference in genes. The question is whether gene expression still sets its odds.

## 2. Question and hypotheses

**Question.** Among neuron types that touch, does gene expression help to predict which pairs form a synapse, on neuron types the model has never seen? Does it help for stable connections and not for variable ones?

All quantities below are defined in sections 3 to 5.

- **H1. Genes help to predict stable wiring.** Δ_S > 0. Supported if the 95% interval of Δ_S lies above 0.
- **H2, the main hypothesis. Genes help more for stable than for variable wiring.** D = Δ_S − Δ_V > 0. Supported if the 95% interval of D lies above 0. Contradicted if it lies below 0. Otherwise undecided.
- **H3. Genes do not help to predict variable wiring.** Supported if the 95% interval of Δ_V includes 0 and its upper limit is below half the estimate of Δ_S. Otherwise not established.

**Order.** H2 and H3 are tested only if H1 is supported. If H1 fails, the report says that gene expression gave no measurable help on unseen neuron types, and no statement is made about H2 or H3.

**What would count against the hunch.** H1 supported with D near 0 or below it means genes set the odds of variable connections as much as of stable ones.

## 3. Material

### Sources

All inputs were fetched at pinned commits by `code/fetch_data.py`. Sizes and SHA-256 digests are in `data/raw/MANIFEST.json` (35.6 MB in total).

| Source | What is used |
| --- | --- |
| `dwitvliet/nature2021` at `0646af9` (no licence stated) | `tables/connection_classifications.csv` (the authors' class of every cell-to-cell connection), `tables/synapse_list.csv` (every synapse with its dataset), `data/physical_contact/Dataset8_adjacency.csv` and the other six contact matrices, `tables/_neurons.csv` (cell class and whether a cell is embryonic) |
| `cengenproject/connectivity_analysis` at `558d832` (MIT) | `gene_expr_data/070120_Conn_matching_no_over_expression_averaged_neuron.csv` (expression per neuron type, the input of the Taylor analysis), the six gene sets in `gene_sets/`, the list of 84 nerve ring neuron types, and the Taylor wiring and contact matrices for one cross-check |

### Units

- **Neuron type.** A CeNGEN type as named in the expression table. Each Witvliet cell maps to one type by the rule in `code/c4/mapping.py`. The left and right, and dorsal and ventral, members of a class share a type, except where CeNGEN splits them (IL2, RMD and RME into `_DV` and `_LR`, ASE into ASEL and ASER).
- **Type universe.** The types that are in Taylor's list of 84 nerve ring types, have at least one member cell in the Dataset 8 contact matrix, and are embryonic by `tables/_neurons.csv`. Post-embryonic types are left out because the authors do not classify their connections as stable or variable.
- **Sibling groups.** IL2_DV with IL2_LR, RMD_DV with RMD_LR, RME_DV with RME_LR, and ASEL with ASER are kept together in every split and fold, because their expression is nearly the same.
- **Pair.** An ordered pair of different types, presynaptic then postsynaptic.

### Pair universe and features that are not genes

- **Contact.** A pair is in the universe if any member cells of the two types touch in Dataset 8, the adult with contact data. Contact is symmetric, so both orders enter.
- **Baseline features of a pair**, all from geometry and cell class and none from wiring:
  1. log of the summed contact area of the pair in Dataset 8
  2. number of member cell pairs that touch
  3. and 4. log of the total contact area of the presynaptic type with all types in the universe, and the same for the postsynaptic type
  5. and 6. number of types each of the two touches
  7. and 8. number of member cells of each type
  9. the cell class of each type (sensory, inter, motor, modulatory) and the pair of classes

### Wiring classes of a pair

From the authors' cell-level table, over all member cell pairs of the two types in that order.

- **S, stable.** At least one member connection is "stable".
- **D, developmentally dynamic.** Not S, and at least one member connection is "developmentally dynamic".
- **V, variable.** Not S or D, and at least one member connection is "variable".
- **P.** Not S, D or V, and at least one member connection is "post-embryonic brain integration". This should not occur inside the universe and is counted if it does.
- **N, none.** In the pair universe, with no chemical synapse between any members in any of the eight datasets by `synapse_list.csv`.
- **U, unclassified.** A synapse exists in the list but no class in the table.

The primary contrasts are **S against N** and **V against N**, inside the pair universe. D, P and U pairs take no part in them.

### Genes

- **Expression.** log(1 + value) of the matched expression table, then each gene standardised across the types of the universe. Genes with zero variance are dropped.
- **Primary gene set.** All genes of the matched table, or its 5,000 most variable genes. One of the two is chosen in development by the rule in section 6 and fixed at the freeze.
- **Secondary gene sets.** Adhesion molecules, homeobox genes, GPCRs, nuclear hormone receptors and innexins, as listed in `gene_sets/`.

Using the expression and contact of test types to standardise features involves no wiring label. It is declared here as allowed.

## 4. Development and test material

- **Split of types.** Sibling groups are sorted inside each cell class by the SHA-256 of the text `C4-2026-11-29|` followed by the group's first type name. They are dealt alternately to test and development, test first. The split is made by `code/c4/split.py` from type names and classes only.
- **Development material.** The wiring classes of pairs whose two types are both development types.
- **Test material.** The wiring classes of every pair with at least one test type. They stay sealed until the test command runs. The loader refuses to return them in development, and gate G3 checks that.
- **Confirmatory pairs.** The statistics of section 5 are computed on pairs with at least one test type. Pairs of two development types are scored too and reported apart, labelled as not confirmatory.

## 5. Models and measures

### Model

Kernel ridge regression on pairs, with targets +1 for the positive class and −1 for N, centred on the training mean.

- **Baseline kernel K_B.** The mean of a Gaussian kernel on the standardised continuous features 1 to 8 (width set to the median distance between pairs of the universe) and a linear kernel on the class indicators, each scaled to unit mean diagonal over the pair universe, plus a constant. Standardising and scaling use features only, over all pairs of the universe.
- **Gene kernel K_G.** With G the similarity of types (the inner product of standardised expression divided by the number of genes), K_G of two pairs is the mean of three terms. These are the similarity of their presynaptic types, the similarity of their postsynaptic types, and the product of the two. It is scaled to unit mean diagonal over the pair universe.
- **Two models.** The baseline model uses K_B. The gene model uses K_B + γ K_G.
- **Tuning.** The ridge penalty λ is chosen from 10^−3, 10^−2.5, …, 10^1 times the number of training pairs, and γ from 0.3, 1 and 3. Both are chosen inside each training set by 3-fold cross-validation over training types, by AUC.

### Held-out neuron types

- **Outer loop.** 5 folds over sibling groups of types, repeated 20 times with seeds 0 to 19. A model is trained on pairs whose two types are both in the training folds, and scores every pair that has a type in the held-out fold.
- **Score of a pair.** The mean of its held-out scores within a repeat, then the mean over the 20 repeats.
- **Matching.** In each training set the positives of the larger of S and V are subsampled at random to the number of positives of the smaller, with a new draw in each fold and repeat. The N pairs are shared. This keeps the two contrasts equally hard to learn.

### Measures

- **AUC_S and AUC_V.** The area under the ROC curve of the pair scores, S against N and V against N, on the confirmatory pairs.
- **Δ_S and Δ_V.** AUC of the gene model minus AUC of the baseline model, for each contrast.
- **D.** Δ_S − Δ_V.
- **Intervals.** Sibling groups of types are resampled with replacement 2,000 times. A pair's weight is the product of the times its two types were drawn. The 95% interval is the 2.5th to 97.5th percentile. The models are not refitted in the resampling.

## 6. Controls and gates before the test

Stage B. All of these run on development material or on simulated labels. The test command may run only after every gate has passed or its stated fallback has been taken, and after the freeze of section 9.

- **G1. Mapping.** Every type in the universe has at least one cell. No cell maps to two types. The table of cells that map to no type is saved.
- **G2. Input integrity.** The class totals of the authors' table are 829 stable, 298 developmentally dynamic, 1,995 variable and 554 post-embryonic, as read from the file before this protocol was written.
- **G3. No leak.** In development the loader returns no wiring class for a pair with a test type. The development outputs are byte-identical when every sealed class is scrambled.
- **G4. Numbers.** The AUC code agrees with the rank formula of SciPy, the weighted AUC with unit weights equals the plain AUC, the kernel ridge solution agrees with ordinary ridge regression on a small case, and a repeated run gives identical output.
- **G5. Negative control, simulated.** Labels are simulated on the real features of all types with no gene effect in either class. Over at least 20 simulated sets, H1 is declared supported in at most 10%, and H2 in at most 10%.
- **G6. Positive control, simulated.** Labels are simulated with a planted gene rule in the "specified" class and none in the "chance" class. The planted rule is a random sum of ten gene-pair products plus one presynaptic and one postsynaptic gene term. Its strength is set so that the true Δ is 0.10, and again for 0.05. At 0.10, H1 and H2 are each declared supported in at least 80% of at least 20 simulated sets.
  - **Fallback.** If power at 0.10 is below 80%, the test still runs. The report must then state the smallest effect the design detects, and H3 is reported as a description only.
- **Size of the simulations.** G5 and G6 use the same pipeline with 5 repeats in place of 20 and 500 resamples in place of 2,000, to keep them short. The class sizes and the strength of the contact effect are set from the development pairs.
- **G7. Development run.** The full pipeline runs end to end on the development pairs with real classes, and again with expression shuffled between types of the same cell class. These numbers are tuning, not results.

**Choices allowed in development, fixed at the freeze.** The primary gene set (all genes or the 5,000 most variable) is the one with the higher development AUC of the gene model for S against N. Nothing else is tuned on real classes.

## 7. Analysis plan

### Primary

H1, H2 and H3 as in section 2, with the primary gene set, on the confirmatory pairs.

### Secondary, all on the confirmatory pairs and all labelled secondary

1. **Gene sets.** Δ_S and Δ_V for each secondary gene set, and for 100 random gene sets of the size of the adhesion set. The adhesion set's Δ_S is placed among the random sets. For these runs γ and λ are fixed at the medians chosen in the primary run, and 3 repeats are used.
2. **Transfer.** The gene model trained on S against N scores the V pairs. Its AUC for V against N, minus that of the baseline model trained the same way.
3. **How many animals.** The mean gene-model score minus baseline-model score of the S-against-N models, by the number of datasets (0 to 8) in which the pair has a synapse.
4. **Developmentally dynamic pairs.** Δ for D against N.
5. **Held-out regime.** Δ_S and Δ_V apart for pairs with one held-out type and with two.
6. **Without matching.** H2 with no subsampling of the larger class.
7. **Weak stable connections.** Δ_S when S is limited to pairs whose synapse count in Dataset 8 is at or below the 75th percentile of the V pairs' largest count in any dataset.
8. **Permutation.** Δ_S recomputed 100 times with expression shuffled between types of the same cell class, with 2 repeats each. The share of shuffles that reach the observed Δ_S.
9. **Taylor's wiring.** Δ_S when S is replaced by the connections of the Taylor nerve ring matrix, as a cross-check of the class definition.

Secondary results cannot change the verdicts on H1 to H3.

## 8. Stopping rules

- The test command runs **once**. Its outputs are never overwritten. A crash before any result is written is logged as an amendment, fixed, and the command is run again.
- If a gate fails and has no fallback, the fault is fixed and the gate is rerun. If it cannot be fixed, the study stops before the test and reports why.
- If the pair universe holds fewer than 100 S pairs or fewer than 100 V pairs among the confirmatory pairs, the test runs and the report states that the design is underpowered.
- Any change after the freeze is a dated entry in `AMENDMENTS.md`. Analyses added after the test results are read are labelled post hoc.

## 9. Freeze and compute

- **Freeze.** `FROZEN.md` records the date and the SHA-256 of this protocol, the input manifest, every file under `code/`, the split, and the development and simulation outputs. Stage A is the freeze of this protocol before wiring classes are read. Stage B is the freeze after the gates, before the test.
- **Compute.** CPU only. Development and simulations run on the laptop inside the memory cage or on the MacBook Air through `corvid run --on mac`. The test runs on the MacBook Air, with Python 3.9 and the pinned packages of `requirements.txt`. The machine and package versions are written into the run record.
- **Budget.** No paid compute.
