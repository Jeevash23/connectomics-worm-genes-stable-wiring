# C4. Do genes write the stable wiring of the worm? Report

**Label.** Prospective. The protocol was frozen before any wiring class was read. It was amended three times before the test, each time before any class of a held-back pair was read. The test ran once, on 29 November 2026. The secondary analyses cannot change the verdicts.

**Read with.** `PROTOCOL.md`, `AMENDMENTS.md`, `FROZEN.md`, `REVIEW-before-freeze.md` and `DECISIONS.md`. The protocol and the amendments were written by a language-model assistant that coordinated the study, and the author had not read them when the test ran. The author chose to run the test after the power gate had failed.

Every number below is filled in from the saved outputs by `code/make_report_v2.py`. Its `--check` mode regenerates the report and compares.

## In short

- **Genes help, for stable and for variable wiring.** With the true expression profiles the model predicts the wiring of held-back neuron types better than with any of 200 shuffled assignments. That holds for stable pairs (p 0.005) and for variable pairs (p 0.005), beyond the contact features, cell class and type identity held by the baseline. H1 is supported.
- **The planned contrast favours stable wiring.** The true profiles remove 23% of the ordering errors left by the shuffled profiles for stable pairs, and 1.6% of those left for variable pairs. In plain AUC the gains are 0.0070 and 0.0028. D is 0.21 (0.09 to 0.31). By the rule fixed before the test, H2 is supported.
- **That contrast cannot tell one shared rule from a separate rule for stable wiring.** Three things bear on it.
  1. Genes help for variable pairs too, so H3 is not established. In simulations with a gene rule for stable pairs only, the variable contrast was almost never significant (0 of 20 sets at strength 0.75 and 1 of 20 at 0.90). In the test it was. This argues against a rule for stable wiring only.
  2. The direction depends on the scale and the design. Without matching, variable pairs gain more in plain AUC (0.0123 against 0.0070). On pairs of two held-back types they also gain more in plain AUC, though that subset is small.
  3. A post hoc simulation with one gene-shaped propensity for all pairs gave D above 0 in every set that had a gene rule. H2 was declared in 9 of 20 sets at one strength and in 9 of 10 at another. The strengths were chosen after the test to match its gain for stable pairs (section 8.4).
- **The reading this report proposes.** Expression profiles carry information about which touching pairs form synapses, for both classes. One shared propensity can produce the contrast the test found. The data cannot tell it apart from a shared rule plus an extra rule for stable wiring. A rule for stable wiring alone is disfavoured. The one-propensity simulation is not a full account either. It orders variable pairs too well, and it has too few connections that appear in only one to three animals.
- **How sure.** A separate checker recomputed the headline numbers from the saved scores (22 values, largest difference 0.0). The test was reproduced on a second machine (88 values, 0 differ). A second reviewer read this report and the post hoc code, and the text was corrected after that review (`REVIEW-of-report.md`). The design had failed its power gate before the test, and the author chose to run it. The material is one species, one brain region and 74 neuron types.

## 1. The question

Among neuron types that touch in the nerve ring of *C. elegans*, does gene expression help to predict which pairs form a synapse, on neuron types the model has never seen? Does it help for connections that are stable across animals and not for those that vary?

## 2. Material and method

- **Wiring.** The eight worm brains of Witvliet et al. 2021, with the authors' own class for each connection. A pair of types is stable (S) if any of its cell-to-cell connections is stable, variable (V) if it has only variable ones, and none (N) if the types touch but no synapse was found in any animal.
- **Genes.** Expression per neuron type from CeNGEN, as used by Taylor et al. 2021, 13391 genes.
- **Units.** 74 embryonic nerve ring neuron types and the 3304 ordered pairs of them that touch in the adult.
- **Held-back types.** Half the types were held back by a hash of their names. The 2542 pairs with at least one held-back type are the confirmatory pairs. Their classes were sealed until the test. Among them 172 are stable, 640 variable and 1655 none.
- **Model.** Kernel ridge regression that scores a pair as S against N, or as V against N. Every score of a pair comes from a model that never saw either the pair or any pair with the held-out type. The baseline kernel holds contact geometry, cell class and type identity. The gene model adds a kernel built from the similarity of expression profiles.
- **Measure.** The gene model is run with the true profiles and with profiles shuffled between types of the same cell class, 200 times. The gain is the AUC with the true profiles minus the mean AUC over shuffles. The relative gain divides the gain by one minus that mean. D is the relative gain for S minus that for V.
- **Rules.** H1 is supported if the true profiles beat the shuffles for S at p at most 0.05. H2, the main hypothesis, is supported if the 95% interval of D lies above 0. By Amendment 3 an interval below 0 is worded "not supported", and H3 is a description only. H2 and H3 are read only if H1 is supported.

## 3. The test

| | Stable against none | Variable against none |
| --- | --- | --- |
| AUC of the baseline model | 0.969 (0.939 to 0.986) | 0.820 (0.779 to 0.856) |
| AUC of the gene model, shuffled profiles (mean) | 0.9689 | 0.8202 |
| AUC of the gene model, true profiles | 0.9760 | 0.8230 |
| Gain in AUC | 0.0070 (0.0020 to 0.0146) | 0.0028 (0.0010 to 0.0048) |
| Relative gain | 0.226 (0.102 to 0.327) | 0.016 (0.005 to 0.027) |
| Permutation p, one-sided | 0.0050 | 0.0050 |

D is 0.210, with a 95% interval from 0.089 to 0.312. Intervals resample sibling groups of types 2000 times.

**Verdicts as written by the test.** H1 is supported. H2 is supported. H3 is not established, and is a description only.

**On pairs of two held-back types.** These 878 pairs involve no development type at all. The relative gain is 0.110 for S (p 0.0149) and 0.019 for V (p 0.0100). D is 0.091.

**Settings.** With the true profiles the stable model chose γ 0.3 and λ 1e-05, and the variable model chose γ 0.1 and λ 0.001. The smallest λ on the grid is 1e-05.

**Reading.** The true profiles beat every one of the 200 shuffles for stable pairs and for variable pairs. For stable pairs the highest AUC of any shuffle was 0.9708, against 0.9760 with the true profiles. So gene expression carries information about the wiring of neuron types the model never saw, beyond the contact features, cell class and type identity held by the baseline. Both p-values are the smallest that 200 shuffles allow, so they do not say which class is helped more. On the relative scale the gain is far larger for stable pairs, and H2 is supported by its rule. H3 fails, because genes help for variable pairs too. Here the plain gain in AUC points the same way as the relative gain. It does not do so everywhere, as sections 5, 6 and 8 show.

## 4. What the design could detect

Classes were simulated on the real contact areas and expression profiles, with a gene rule planted or not. These are controls, not results. "Strength" is the share of ordering errors the planted rule removes when it is known exactly.

| Simulated condition | Sets | H1 supported | H2 supported | Mean relative gain, "specified" class | Mean D |
| --- | --- | --- | --- | --- | --- |
| No gene effect | 20 | 1 | 0 | -0.004 | -0.004 |
| Same effect in both classes, strength 0.50 | 20 | 18 | 0 | 0.137 | -0.091 |
| "Specified" class only, strength 0.25 | 10 | 3 | 0 | 0.038 | 0.039 |
| "Specified" class only, strength 0.50 | 20 | 15 | 4 | 0.072 | 0.071 |
| "Specified" class only, strength 0.75 | 20 | 20 | 12 | 0.211 | 0.216 |
| "Specified" class only, strength 0.90 | 20 | 19 | 18 | 0.270 | 0.270 |
| "Specified" class only, sparse rule, strength 0.50 | 10 | 3 | 0 | 0.030 | 0.032 |

- **False alarms are rare.** With no gene effect, H1 was declared in 1 of 20 sets and H2 in 0. With the same effect in both classes, H2 was declared in 0 of 20.
- **The power gate failed.** At strength 0.50 the design declared H1 in 15 of 20 sets and H2 in 4. The gate asked for 16 of 20 for each. The protocol's fallback was taken.
- **The model recovers a small part of a planted effect.** At strength 0.50 the mean relative gain was 0.072, against 0.53 for the rule itself. A relative gain measured here is therefore a floor on the effect, not its size.
- **Which way D leans depends on what an equal effect means.** When both classes gain the same share of their errors, D leans negative. In those sets the mean D was -0.091, and its interval lay below 0 in 5 of 20 sets. When one gene effect acts on the odds of every pair, D leans strongly positive (section 8.4). Amendment 3 said that the lean makes the rule for H2 stricter. That holds only under the first meaning.
- **Sparse rules are not seen.** A rule made of ten single-gene products was detected in 3 of 10 sets. A failed H1 would say little about such rules.

**Against that yardstick.** The relative gain for stable pairs in the test, 0.226, is about what the design recovered from a planted rule of strength 0.75 to 0.90 (means of 0.211 and 0.270). The planted rules need not be as easy to learn as the real one, and the size of the gain depends on the model's setting (section 8.1), so this is a rough guide only. For H2 the design came near 80% power only at strength 0.90, with H2 declared in 18 of 20 sets against 12 of 20 at 0.75.

## 5. Secondary analyses

They use 100 shuffles and cannot change the verdicts. Relative gains are shown with their 95% intervals and the permutation p.

| Analysis | Relative gain, S | p | Relative gain, V | p | D |
| --- | --- | --- | --- | --- | --- |
| Baseline without contact areas | 0.083 (0.046 to 0.121) | 0.010 | 0.018 (0.005 to 0.032) | 0.010 | 0.064 (0.026 to 0.102) |
| Without matching | 0.226 (0.110 to 0.331) | 0.010 | 0.072 (0.025 to 0.120) | 0.010 | 0.153 (0.037 to 0.254) |
| Weak stable connections only (7 pairs) | -0.120 (-0.546 to 0.211) | 0.802 | 0.003 (0.000 to 0.007) | 0.069 | -0.124 (-0.549 to 0.207) |
| Adhesion molecules (138 genes) | 0.112 (0.050 to 0.178) | 0.010 | 0.060 (-0.021 to 0.127) | 0.010 | 0.052 (-0.027 to 0.144) |
| Homeobox genes (72) | 0.034 (0.002 to 0.080) | 0.010 | 0.017 (0.001 to 0.031) | 0.010 | 0.017 (-0.013 to 0.062) |
| GPCRs (991) | 0.038 (-0.006 to 0.086) | 0.030 | 0.000 (-0.004 to 0.006) | 0.248 | 0.037 (-0.007 to 0.084) |
| Nuclear hormone receptors (190) | 0.085 (0.009 to 0.191) | 0.010 | 0.004 (-0.003 to 0.012) | 0.139 | 0.081 (0.005 to 0.185) |
| Innexins (12) | 0.025 (-0.041 to 0.092) | 0.168 | 0.006 (-0.007 to 0.017) | 0.218 | 0.020 (-0.045 to 0.086) |

| Analysis with one positive class | Positive pairs | Relative gain | p |
| --- | --- | --- | --- |
| Transfer. The stable model scored on variable against none | | 0.011 (-0.058 to 0.072) | 0.050 |
| Developmentally dynamic against none | 75 | 0.104 (0.032 to 0.227) | 0.010 |
| Taylor's wiring against none | 328 | 0.121 (0.032 to 0.210) | 0.010 |

**The baseline without contact areas needs care.** In ten simulated sets with no gene effect, scored with this baseline, H1 was declared in 6 and the mean relative gain for the "specified" class was 0.037.

**By the number of animals with the synapse.** The mean score of the stable model with the true profiles minus its mean score with shuffled profiles, on confirmatory pairs.

| Animals with a synapse | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Pairs | 1655 | 262 | 144 | 106 | 85 | 49 | 55 | 40 | 146 |
| Mean difference | -0.0013 | 0.0014 | 0.0119 | 0.0122 | 0.0006 | -0.0118 | 0.0128 | 0.0256 | 0.0464 |

**Reading.**

- **Without matching.** The variable model then trains on all its positive pairs. Its relative gain rises to 0.072. Its gain in plain AUC is 0.0123, above the stable model's 0.0070. D stays above 0 on the relative scale.
- **Without contact areas.** The gains are larger, but this baseline is not a clean control. In simulated sets with no gene effect it still gave "H1 supported" in 6 of 10, because the profiles predict how much two types touch.
- **Weak stable connections.** Only 7 such pairs are among the confirmatory pairs. This analysis says nothing.
- **Gene sets.** Adhesion molecules, homeobox genes and nuclear hormone receptors each beat every shuffle for stable pairs. Adhesion molecules and homeobox genes also do so for variable pairs. Innexins help for neither class.
- **Transfer.** The stable model's gene part helps little in telling variable pairs from none.
- **Other classes.** The true profiles also help for developmentally dynamic pairs and for Taylor's wiring.
- **By the number of animals.** The lift from the true profiles is near zero for pairs wired in no animal or in one. It is uneven in between and largest for pairs wired in seven or eight.

## 6. The design as first frozen

The primary analysis of the Stage A protocol was run on the same material, for the record. It compares the gene model with the baseline model and has no shuffle reference. Development showed before the test that its gain does not need the true profiles, so it cannot be read as being about genes.

| | Stable | Variable |
| --- | --- | --- |
| AUC of the baseline model | 0.960 | 0.791 |
| AUC of the gene model | 0.973 | 0.818 |
| Δ | 0.0129 (0.0049 to 0.0238) | 0.0271 (0.0137 to 0.0415) |

Its D is -0.0142 (-0.0277 to -0.0001). By its own rules H1 is supported, H2 is contradicted and H3 is not established.

## 7. Checks on the numbers

- **Independent recomputation.** A separate language-model assistant, which saw neither the code nor the verdict file, recomputed the statistics of section 3 from the saved pair scores with its own script. All 22 point values agree, with a largest difference of 0.0. Its own bootstrap put D between 0.085 and 0.314. Files are in `results/recheck/`.
- **Reproduction on a second machine.** The test ran on a MacBook Air. The same code and data were then run on a Linux laptop in a scratch copy. Of 88 values in the verdict file, 0 differ. This is a reproduction and not a second test. Files are in `results/reproduction-laptop/`.
- **Pipeline gates.** G1 to G4 passed again with the final code on the day of the test, before the freeze. Gate G3 checks that no class of a confirmatory pair could be read before the test.

## 8. After the test

Everything in this section is **post hoc**. It was written and run after the test had been read, and it cannot change the verdicts.

### 8.1 The setting chosen by the true profiles

With the true profiles the stable model chose a setting that few shuffles chose (section 3). The permutation test is valid whatever each assignment chooses. The size of the gain could still owe something to the setting, so the true profiles and the same 200 shuffles were all run at one fixed setting.

| Fixed setting for the stable model | Reference AUC, S | Relative gain, S | p, S | Relative gain, V | D |
| --- | --- | --- | --- | --- | --- |
| The one the true profiles chose (γ 0.3, λ 1e-05) | 0.9681 | 0.246 (0.137 to 0.365) | 0.005 | 0.014 | 0.232 (0.127 to 0.349) |
| The same γ with the λ most shuffles chose (γ 0.3, λ 0.0001) | 0.9694 | 0.160 (0.087 to 0.245) | 0.005 | 0.014 | 0.146 (0.076 to 0.230) |
| The one most shuffles chose (γ 0.03, λ 0.0001) | 0.9689 | 0.034 (0.011 to 0.065) | 0.005 | 0.005 | 0.029 (0.007 to 0.060) |

For stable pairs the true profiles beat every shuffle at each fixed setting, so the existence of the gain does not depend on the setting. Its size does. The relative gain runs from 0.034 at the setting most shuffles chose to 0.246 at the one the true profiles chose. The first of these is the neutral row, because the second was picked for doing best with the true profiles on the development pairs. The baseline model alone does slightly worse at the smallest λ (0.9674) than at the λ frozen for it (0.9688).

### 8.2 One held-back type or two

| Confirmatory pairs with | Pairs | Stable pairs | Relative gain, S | p, S | Relative gain, V | p, V | D |
| --- | --- | --- | --- | --- | --- | --- | --- |
| One held-back type | 1664 | 118 | 0.255 (0.117 to 0.378) | 0.005 | 0.015 | 0.020 | 0.240 (0.104 to 0.360) |
| Two held-back types | 878 | 54 | 0.110 (-0.303 to 0.424) | 0.015 | 0.019 | 0.010 | 0.091 (-0.332 to 0.397) |

The true profiles help in both groups. With two held-back types there are only 54 stable pairs, and the interval of D is too wide to say which class gains more.

### 8.3 Which class gains more, measure by measure

| Measure | Kind | Stable | Variable | Larger |
| --- | --- | --- | --- | --- |
| Relative gain, confirmatory pairs | prospective, the planned measure | 0.226 | 0.016 | stable |
| Gain in AUC, confirmatory pairs | prospective, reported beside it | 0.0070 | 0.0028 | stable |
| Relative gain, pairs of two held-back types | prospective, reported beside it | 0.110 | 0.019 | stable |
| Gain in AUC, pairs of two held-back types | prospective, reported beside it | 0.0021 | 0.0036 | variable |
| Relative gain, without matching | secondary | 0.226 | 0.072 | stable |
| Gain in AUC, without matching | secondary | 0.0070 | 0.0123 | variable |
| Gene model against baseline, Stage A | the design as first frozen | 0.0129 | 0.0271 | variable |

Stable pairs gain more in all 3 relative comparisons and in 1 of the 4 comparisons in plain AUC. The rows are not independent. The relative rows share one estimate for stable pairs, because matching never removes a stable pair, and the pairs of two held-back types are part of the confirmatory pairs. The Stage A row does not isolate genes (section 6). The relative scale was the planned one. Its direction is not a property of the data alone, because stable pairs start from an AUC near 0.97 and variable pairs from one near 0.82.

### 8.4 Would one propensity give the same picture?

Classes were simulated from a single propensity per pair. It is the sum of a contact term, one planted gene rule and a factor that no feature knows. In each of eight animals the synapse appears by chance with that propensity. A pair is "stable" if wired in at least seven animals, "none" if in no animal and "variable" otherwise. The gene rule is the same for every pair, so nothing specifies "stable" pairs separately. The frozen pipeline was then run on these classes with the lighter settings of the gate simulations, which are 39 shuffles, 2 repeats and 300 resamples. The strengths were chosen after the test, so that the gain for "stable" pairs would be near the one observed. That match is by construction. What the simulation adds is what happens to "variable" pairs and to D.

| Simulated condition | Sets | Rule known exactly, S | Rule known exactly, V | Recovered relative gain, S | Recovered relative gain, V | Mean D | D above 0 | H2 declared | V significant |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| One propensity, strength 0.75 | 20 | 0.77 | 0.24 | 0.148 | 0.021 | 0.127 | 20 | 9 | 20 |
| One propensity, strength 0.90 | 10 | 0.88 | 0.33 | 0.278 | 0.030 | 0.249 | 10 | 9 | 9 |
| One propensity, no gene rule | 10 | 0.00 | 0.00 | -0.008 | 0.001 | -0.009 | 3 | 0 | 0 |
| A rule for stable pairs only, strength 0.75 (section 4) | 20 | 0.81 | 0.00 | 0.211 | -0.005 | 0.216 | | 12 | 0 |
| A rule for stable pairs only, strength 0.90 (section 4) | 20 | 0.91 | 0.00 | 0.270 | -0.000 | 0.270 | | 18 | 1 |
| The test, for comparison | | | | 0.226 | 0.016 | 0.210 | | | |

"V significant" counts the sets in which the true profiles beat the shuffles for "variable" pairs at p at most 0.05.

**One shared propensity can produce the contrast the test found.** With one rule acting on all pairs, D was above 0 in every set and H2 was declared in 9 of 20 and 9 of 10 sets. A rule for stable pairs only gives a D of similar size. So D cannot tell the two apart, and a shared rule plus an extra rule for stable wiring would fit as well.

**Why the share is small for variable pairs.** Two things make it so.

- **Chance.** Chance decides which pairs with low or middling odds get a synapse. Most of the errors left for "variable" pairs then cannot be removed by contact or genes. Even the exact rule removes only 0.24 of them, against 0.77 for "stable" pairs.
- **Matching.** The planned design trains the variable model on as many positive pairs as the stable model has, and there are 844 variable pairs against 245 stable ones. In the test, the relative gain for variable pairs rose from 0.016 to 0.072 without matching.

**What does separate the two readings.** A rule for stable pairs only almost never made the "variable" contrast significant (0 of 20 sets at strength 0.75 and 1 of 20 at 0.90). One propensity did so in 20 of 20 and 9 of 10 sets. In the test it was significant. This argues against a rule for stable wiring only. It does not argue against an extra one.

**Where one propensity fails.** The simulation shows that one propensity is sufficient for the contrast. It is not a full account of the worm.

- **Variable pairs are ordered too well.** Its reference model orders "variable" pairs with an AUC of 0.90, against 0.82 in the test. For "stable" pairs the two agree (0.97 against 0.97). The gate simulations, which gave variable pairs their own weaker dependence on contact, matched the test better on this figure (0.82).
- **Too few connections appear in few animals.** Among real pairs with a synapse in at least one animal, 60% have it in one to three animals and 17% in four to six. The simulation gives 51% and 27%.
- **The eight brains are not replicates.** They span development from the first larval stage to the adult. The simulation treats them as independent draws, so part of what it calls chance is age.

Something more than one propensity with independent chance is needed for variable wiring. It could be noise in the labels, differences between animals or ages, or a second process. This study cannot say which.

## 9. Limits

- **Power.** The design failed its power gate. Section 4 says what it could and could not detect.
- **H2 does not separate two rules from one.** Section 8.4 shows that one propensity gives the same contrast.
- **Variable connections are less certain labels than stable ones.** A pair counted as none might form a variable synapse in a ninth animal. A lower gain for variable pairs can come from that alone.
- **The classes are partly defined by strength.** The authors' script `classify_edges.py` first sets aside the very weak connections and later places all of them in the variable class. It calls a connection stable when it is present in at least seven of the eight animals. So the contrast between stable and variable pairs is in part a contrast between strong and weak pairs by construction. This was noticed on 29 November 2026, after the test, when the script was read again.
- **The scale can decide the direction.** The plain gain and the relative gain need not agree on which class gains more. Both are in section 3.
- **What H1 means.** Similar expression predicting the partners of an unseen type can work through shared neighbourhood or lineage. It does not show adhesion codes.
- **What the shuffles test.** They keep each type's cell class but break any link between its profile and its contact neighbourhood. The true profiles can win if expression tracks which types a neuron touches, which the baseline holds only through eight features of a pair. The baseline without contact areas shows this route at work (section 5).
- **Related types sit on both sides of the split.** Only four sibling groups are kept together. AVD, for example, is a development type while AVA and AVE are held back. The model can borrow partners from a related type. That is fair prediction, but the effective sample is smaller than the number of held-back types, and no analysis leaves out one family at a time.
- **Contact area may itself follow from synapses.** The baseline that includes it is the strict control. It may hide part of a real effect.
- **Intervals are conditional on the fitted models.** They resample neuron types but do not refit, and they treat related types as independent, so they are somewhat too narrow. The relative gain for stable pairs has a small denominator.
- **One setting sat at the edge of its grid.** The grid was not extended further (Amendment 2).
- **One animal species, one brain region, 74 neuron types.** Neuron types are the units, so the sample is small.
- **Process.** The protocol and all three amendments were written by the coordinating assistant while the author was away. The first two amendments changed the measure after development runs. The Stage A design is reported in section 6 so that readers can judge.

## 10. What next

Open points.

1. **Read `PROTOCOL.md` and `AMENDMENTS.md`, and judge the process.** All of it was written by the coordinating assistant. Amendments 1 and 2 changed the measure after development runs and before the test. The note on finding 3 in `REVIEW-before-freeze.md` gives the reasons. Section 6 shows what the first design says.
2. **What to claim.** The proposed reading is the one in "In short". Genes carry information about wiring on unseen neuron types beyond the baseline's contact features, for stable and variable connections alike. The contrast between the classes cannot separate one shared propensity from an extra rule for stable wiring, and a rule for stable wiring alone is disfavoured.
3. **Whether to go on.** Three ways forward, none started.
   - **Test one propensity against two rules directly.** Model the number of animals with the synapse, from 0 to 8, with age taken into account, and ask whether a second rule for stable pairs improves prediction. It needs a fresh frozen protocol. The held-back types of this study are spent, so a clean test needs other data, for example the first larval stage data of 2025 or another animal.
   - **A second animal with many more neuron types.** The fly's optic lobe has hundreds of types with expression data. Power was the weak point here.
   - **Stop here.** Keep this as a short negative result on the dichotomy in the study's title.
4. **Venue.** As it stands this is a careful result of modest size, not the new discovery a top venue asks for.
