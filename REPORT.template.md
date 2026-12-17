# C4. Do genes write the stable wiring of the worm? Report

**Label.** Prospective. The protocol was frozen before any wiring class was read. It was amended three times before the test, each time before any class of a held-back pair was read. The test ran once, on 29 November 2026. The secondary analyses cannot change the verdicts.

**Read with.** `PROTOCOL.md`, `AMENDMENTS.md`, `FROZEN.md`, `REVIEW-before-freeze.md` and `DECISIONS.md`. The protocol and the amendments were written by a language-model assistant that coordinated the study, and the author had not read them when the test ran. The author chose to run the test after the power gate had failed.

Every number below is filled in from the saved outputs by `code/make_report_v2.py`. Its `--check` mode regenerates the report and compares.

## In short

- **Genes help, for stable and for variable wiring.** With the true expression profiles the model predicts the wiring of held-back neuron types better than with any of {{primary:k_shuffles}} shuffled assignments. That holds for stable pairs (p {{primary:p.S|.3f}}) and for variable pairs (p {{primary:p.V|.3f}}), beyond the contact features, cell class and type identity held by the baseline. H1 is {{primary:verdict.H1}}.
- **The planned contrast favours stable wiring.** The true profiles remove {{primary:point.rg_S|.0f%}}% of the ordering errors left by the shuffled profiles for stable pairs, and {{primary:point.rg_V|.1f%}}% of those left for variable pairs. In plain AUC the gains are {{primary:point.gain_S|.4f}} and {{primary:point.gain_V|.4f}}. D is {{primary:point.D|.2f}} ({{primary:intervals.D.0|.2f}} to {{primary:intervals.D.1|.2f}}). By the rule fixed before the test, H2 is {{primary:verdict.H2}}.
- **That contrast cannot tell one shared rule from a separate rule for stable wiring.** Three things bear on it.
  1. Genes help for variable pairs too, so H3 is {{primary:verdict.H3}}. In simulations with a gene rule for stable pairs only, the variable contrast was almost never significant ({{simx:summary.s_only_0.75.n_p_V_at_most_0.05}} of {{simx:summary.s_only_0.75.n}} sets at strength 0.75 and {{simx:summary.s_only_0.90.n_p_V_at_most_0.05}} of {{simx:summary.s_only_0.90.n}} at 0.90). In the test it was. This argues against a rule for stable wiring only.
  2. The direction depends on the scale and the design. Without matching, variable pairs gain more in plain AUC ({{secondary:without_matching.point.gain_V|.4f}} against {{secondary:without_matching.point.gain_S|.4f}}). On pairs of two held-back types they also gain more in plain AUC, though that subset is small.
  3. A post hoc simulation with one gene-shaped propensity for all pairs gave D above 0 in every set that had a gene rule. H2 was declared in {{prop:summary.one_propensity_0.75.n_H2_supported}} of {{prop:summary.one_propensity_0.75.n}} sets at one strength and in {{prop:summary.one_propensity_0.90.n_H2_supported}} of {{prop:summary.one_propensity_0.90.n}} at another. The strengths were chosen after the test to match its gain for stable pairs (section 8.4).
- **The reading this report proposes.** Expression profiles carry information about which touching pairs form synapses, for both classes. One shared propensity can produce the contrast the test found. The data cannot tell it apart from a shared rule plus an extra rule for stable wiring. A rule for stable wiring alone is disfavoured. The one-propensity simulation is not a full account either. It orders variable pairs too well, and it has too few connections that appear in only one to three animals.
- **How sure.** A separate checker recomputed the headline numbers from the saved scores ({{recheck:n_compared}} values, largest difference {{recheck:largest_abs_difference}}). The test was reproduced on a second machine ({{repro:values_compared}} values, {{repro:values_that_differ}} differ). A second reviewer read this report and the post hoc code, and the text was corrected after that review (`REVIEW-of-report.md`). The design had failed its power gate before the test, and the author chose to run it. The material is one species, one brain region and {{primary:n_types}} neuron types.

## 1. The question

Among neuron types that touch in the nerve ring of *C. elegans*, does gene expression help to predict which pairs form a synapse, on neuron types the model has never seen? Does it help for connections that are stable across animals and not for those that vary?

## 2. Material and method

- **Wiring.** The eight worm brains of Witvliet et al. 2021, with the authors' own class for each connection. A pair of types is stable (S) if any of its cell-to-cell connections is stable, variable (V) if it has only variable ones, and none (N) if the types touch but no synapse was found in any animal.
- **Genes.** Expression per neuron type from CeNGEN, as used by Taylor et al. 2021, {{selfcheck:n_genes.all}} genes.
- **Units.** {{primary:n_types}} embryonic nerve ring neuron types and the {{primary:n_pairs}} ordered pairs of them that touch in the adult.
- **Held-back types.** Half the types were held back by a hash of their names. The {{primary:n_confirmatory}} pairs with at least one held-back type are the confirmatory pairs. Their classes were sealed until the test. Among them {{primary:class_counts_confirmatory.S}} are stable, {{primary:class_counts_confirmatory.V}} variable and {{primary:class_counts_confirmatory.N}} none.
- **Model.** Kernel ridge regression that scores a pair as S against N, or as V against N. Every score of a pair comes from a model that never saw either the pair or any pair with the held-out type. The baseline kernel holds contact geometry, cell class and type identity. The gene model adds a kernel built from the similarity of expression profiles.
- **Measure.** The gene model is run with the true profiles and with profiles shuffled between types of the same cell class, {{primary:k_shuffles}} times. The gain is the AUC with the true profiles minus the mean AUC over shuffles. The relative gain divides the gain by one minus that mean. D is the relative gain for S minus that for V.
- **Rules.** H1 is supported if the true profiles beat the shuffles for S at p at most 0.05. H2, the main hypothesis, is supported if the 95% interval of D lies above 0. By Amendment 3 an interval below 0 is worded "not supported", and H3 is a description only. H2 and H3 are read only if H1 is supported.

## 3. The test

| | Stable against none | Variable against none |
| --- | --- | --- |
| AUC of the baseline model | {{primary:baseline_model.point.auc_base_S|.3f}} ({{primary:baseline_model.intervals.auc_base_S.0|.3f}} to {{primary:baseline_model.intervals.auc_base_S.1|.3f}}) | {{primary:baseline_model.point.auc_base_V|.3f}} ({{primary:baseline_model.intervals.auc_base_V.0|.3f}} to {{primary:baseline_model.intervals.auc_base_V.1|.3f}}) |
| AUC of the gene model, shuffled profiles (mean) | {{primary:point.auc_ref_S|.4f}} | {{primary:point.auc_ref_V|.4f}} |
| AUC of the gene model, true profiles | {{primary:point.auc_true_S|.4f}} | {{primary:point.auc_true_V|.4f}} |
| Gain in AUC | {{primary:point.gain_S|.4f}} ({{primary:intervals.gain_S.0|.4f}} to {{primary:intervals.gain_S.1|.4f}}) | {{primary:point.gain_V|.4f}} ({{primary:intervals.gain_V.0|.4f}} to {{primary:intervals.gain_V.1|.4f}}) |
| Relative gain | {{primary:point.rg_S|.3f}} ({{primary:intervals.rg_S.0|.3f}} to {{primary:intervals.rg_S.1|.3f}}) | {{primary:point.rg_V|.3f}} ({{primary:intervals.rg_V.0|.3f}} to {{primary:intervals.rg_V.1|.3f}}) |
| Permutation p, one-sided | {{primary:p.S|.4f}} | {{primary:p.V|.4f}} |

D is {{primary:point.D|.3f}}, with a 95% interval from {{primary:intervals.D.0|.3f}} to {{primary:intervals.D.1|.3f}}. Intervals resample sibling groups of types {{primary:n_boot}} times.

**Verdicts as written by the test.** H1 is {{primary:verdict.H1}}. H2 is {{primary:verdict.H2}}. H3 is {{primary:verdict.H3}}, and is a description only.

**On pairs of two held-back types.** These {{primary:pairs_of_two_test_types.n_pairs}} pairs involve no development type at all. The relative gain is {{primary:pairs_of_two_test_types.rg_S|.3f}} for S (p {{primary:pairs_of_two_test_types.p.S|.4f}}) and {{primary:pairs_of_two_test_types.rg_V|.3f}} for V (p {{primary:pairs_of_two_test_types.p.V|.4f}}). D is {{primary:pairs_of_two_test_types.D|.3f}}.

**Settings.** With the true profiles the stable model chose γ {{primary:settings_true.S.0}} and λ {{primary:settings_true.S.1}}, and the variable model chose γ {{primary:settings_true.V.0}} and λ {{primary:settings_true.V.1}}. The smallest λ on the grid is 1e-05.

**Reading.** The true profiles beat every one of the {{primary:k_shuffles}} shuffles for stable pairs and for variable pairs. For stable pairs the highest AUC of any shuffle was {{recheck:s_contrast.max_shuffle_auc|.4f}}, against {{primary:point.auc_true_S|.4f}} with the true profiles. So gene expression carries information about the wiring of neuron types the model never saw, beyond the contact features, cell class and type identity held by the baseline. Both p-values are the smallest that {{primary:k_shuffles}} shuffles allow, so they do not say which class is helped more. On the relative scale the gain is far larger for stable pairs, and H2 is supported by its rule. H3 fails, because genes help for variable pairs too. Here the plain gain in AUC points the same way as the relative gain. It does not do so everywhere, as sections 5, 6 and 8 show.

## 4. What the design could detect

Classes were simulated on the real contact areas and expression profiles, with a gene rule planted or not. These are controls, not results. "Strength" is the share of ordering errors the planted rule removes when it is known exactly.

| Simulated condition | Sets | H1 supported | H2 supported | Mean relative gain, "specified" class | Mean D |
| --- | --- | --- | --- | --- | --- |
| No gene effect | {{sim:summary.null.n}} | {{sim:summary.null.n_H1_supported}} | {{sim:summary.null.n_H2_supported}} | {{sim:summary.null.mean_rg_S|.3f}} | {{sim:summary.null.mean_D|.3f}} |
| Same effect in both classes, strength 0.50 | {{sim:summary.both_0.50.n}} | {{sim:summary.both_0.50.n_H1_supported}} | {{sim:summary.both_0.50.n_H2_supported}} | {{sim:summary.both_0.50.mean_rg_S|.3f}} | {{sim:summary.both_0.50.mean_D|.3f}} |
| "Specified" class only, strength 0.25 | {{sim:summary.s_only_0.25.n}} | {{sim:summary.s_only_0.25.n_H1_supported}} | {{sim:summary.s_only_0.25.n_H2_supported}} | {{sim:summary.s_only_0.25.mean_rg_S|.3f}} | {{sim:summary.s_only_0.25.mean_D|.3f}} |
| "Specified" class only, strength 0.50 | {{sim:summary.s_only_0.50.n}} | {{sim:summary.s_only_0.50.n_H1_supported}} | {{sim:summary.s_only_0.50.n_H2_supported}} | {{sim:summary.s_only_0.50.mean_rg_S|.3f}} | {{sim:summary.s_only_0.50.mean_D|.3f}} |
| "Specified" class only, strength 0.75 | {{simx:summary.s_only_0.75.n}} | {{simx:summary.s_only_0.75.n_H1_supported}} | {{simx:summary.s_only_0.75.n_H2_supported}} | {{simx:summary.s_only_0.75.mean_rg_S|.3f}} | {{simx:summary.s_only_0.75.mean_D|.3f}} |
| "Specified" class only, strength 0.90 | {{simx:summary.s_only_0.90.n}} | {{simx:summary.s_only_0.90.n_H1_supported}} | {{simx:summary.s_only_0.90.n_H2_supported}} | {{simx:summary.s_only_0.90.mean_rg_S|.3f}} | {{simx:summary.s_only_0.90.mean_D|.3f}} |
| "Specified" class only, sparse rule, strength 0.50 | {{sim:summary.sparse_s_only_0.50.n}} | {{sim:summary.sparse_s_only_0.50.n_H1_supported}} | {{sim:summary.sparse_s_only_0.50.n_H2_supported}} | {{sim:summary.sparse_s_only_0.50.mean_rg_S|.3f}} | {{sim:summary.sparse_s_only_0.50.mean_D|.3f}} |

- **False alarms are rare.** With no gene effect, H1 was declared in {{sim:summary.null.n_H1_supported}} of {{sim:summary.null.n}} sets and H2 in {{sim:summary.null.n_H2_supported}}. With the same effect in both classes, H2 was declared in {{sim:summary.both_0.50.n_H2_supported}} of {{sim:summary.both_0.50.n}}.
- **The power gate failed.** At strength 0.50 the design declared H1 in {{sim:summary.s_only_0.50.n_H1_supported}} of {{sim:summary.s_only_0.50.n}} sets and H2 in {{sim:summary.s_only_0.50.n_H2_supported}}. The gate asked for 16 of 20 for each. The protocol's fallback was taken.
- **The model recovers a small part of a planted effect.** At strength 0.50 the mean relative gain was {{sim:summary.s_only_0.50.mean_rg_S|.3f}}, against {{sim:summary.s_only_0.50.mean_oracle_rg_S|.2f}} for the rule itself. A relative gain measured here is therefore a floor on the effect, not its size.
- **Which way D leans depends on what an equal effect means.** When both classes gain the same share of their errors, D leans negative. In those sets the mean D was {{sim:summary.both_0.50.mean_D|.3f}}, and its interval lay below 0 in {{sim:summary.both_0.50.n_D_interval_below_0}} of {{sim:summary.both_0.50.n}} sets. When one gene effect acts on the odds of every pair, D leans strongly positive (section 8.4). Amendment 3 said that the lean makes the rule for H2 stricter. That holds only under the first meaning.
- **Sparse rules are not seen.** A rule made of ten single-gene products was detected in {{sim:summary.sparse_s_only_0.50.n_H1_supported}} of {{sim:summary.sparse_s_only_0.50.n}} sets. A failed H1 would say little about such rules.

**Against that yardstick.** The relative gain for stable pairs in the test, {{primary:point.rg_S|.3f}}, is about what the design recovered from a planted rule of strength 0.75 to 0.90 (means of {{simx:summary.s_only_0.75.mean_rg_S|.3f}} and {{simx:summary.s_only_0.90.mean_rg_S|.3f}}). The planted rules need not be as easy to learn as the real one, and the size of the gain depends on the model's setting (section 8.1), so this is a rough guide only. For H2 the design came near 80% power only at strength 0.90, with H2 declared in {{simx:summary.s_only_0.90.n_H2_supported}} of {{simx:summary.s_only_0.90.n}} sets against {{simx:summary.s_only_0.75.n_H2_supported}} of {{simx:summary.s_only_0.75.n}} at 0.75.

## 5. Secondary analyses

They use {{secondary:baseline_without_area.k_shuffles}} shuffles and cannot change the verdicts. Relative gains are shown with their 95% intervals and the permutation p.

| Analysis | Relative gain, S | p | Relative gain, V | p | D |
| --- | --- | --- | --- | --- | --- |
| Baseline without contact areas | {{secondary:baseline_without_area.point.rg_S|.3f}} ({{secondary:baseline_without_area.intervals.rg_S.0|.3f}} to {{secondary:baseline_without_area.intervals.rg_S.1|.3f}}) | {{secondary:baseline_without_area.p.S|.3f}} | {{secondary:baseline_without_area.point.rg_V|.3f}} ({{secondary:baseline_without_area.intervals.rg_V.0|.3f}} to {{secondary:baseline_without_area.intervals.rg_V.1|.3f}}) | {{secondary:baseline_without_area.p.V|.3f}} | {{secondary:baseline_without_area.point.D|.3f}} ({{secondary:baseline_without_area.intervals.D.0|.3f}} to {{secondary:baseline_without_area.intervals.D.1|.3f}}) |
| Without matching | {{secondary:without_matching.point.rg_S|.3f}} ({{secondary:without_matching.intervals.rg_S.0|.3f}} to {{secondary:without_matching.intervals.rg_S.1|.3f}}) | {{secondary:without_matching.p.S|.3f}} | {{secondary:without_matching.point.rg_V|.3f}} ({{secondary:without_matching.intervals.rg_V.0|.3f}} to {{secondary:without_matching.intervals.rg_V.1|.3f}}) | {{secondary:without_matching.p.V|.3f}} | {{secondary:without_matching.point.D|.3f}} ({{secondary:without_matching.intervals.D.0|.3f}} to {{secondary:without_matching.intervals.D.1|.3f}}) |
| Weak stable connections only ({{secondary:weak_stable.n_weak_S_confirmatory}} pairs) | {{secondary:weak_stable.point.rg_S|.3f}} ({{secondary:weak_stable.intervals.rg_S.0|.3f}} to {{secondary:weak_stable.intervals.rg_S.1|.3f}}) | {{secondary:weak_stable.p.S|.3f}} | {{secondary:weak_stable.point.rg_V|.3f}} ({{secondary:weak_stable.intervals.rg_V.0|.3f}} to {{secondary:weak_stable.intervals.rg_V.1|.3f}}) | {{secondary:weak_stable.p.V|.3f}} | {{secondary:weak_stable.point.D|.3f}} ({{secondary:weak_stable.intervals.D.0|.3f}} to {{secondary:weak_stable.intervals.D.1|.3f}}) |
| Adhesion molecules ({{secondary:gene_set_cams.n_genes}} genes) | {{secondary:gene_set_cams.point.rg_S|.3f}} ({{secondary:gene_set_cams.intervals.rg_S.0|.3f}} to {{secondary:gene_set_cams.intervals.rg_S.1|.3f}}) | {{secondary:gene_set_cams.p.S|.3f}} | {{secondary:gene_set_cams.point.rg_V|.3f}} ({{secondary:gene_set_cams.intervals.rg_V.0|.3f}} to {{secondary:gene_set_cams.intervals.rg_V.1|.3f}}) | {{secondary:gene_set_cams.p.V|.3f}} | {{secondary:gene_set_cams.point.D|.3f}} ({{secondary:gene_set_cams.intervals.D.0|.3f}} to {{secondary:gene_set_cams.intervals.D.1|.3f}}) |
| Homeobox genes ({{secondary:gene_set_homeobox.n_genes}}) | {{secondary:gene_set_homeobox.point.rg_S|.3f}} ({{secondary:gene_set_homeobox.intervals.rg_S.0|.3f}} to {{secondary:gene_set_homeobox.intervals.rg_S.1|.3f}}) | {{secondary:gene_set_homeobox.p.S|.3f}} | {{secondary:gene_set_homeobox.point.rg_V|.3f}} ({{secondary:gene_set_homeobox.intervals.rg_V.0|.3f}} to {{secondary:gene_set_homeobox.intervals.rg_V.1|.3f}}) | {{secondary:gene_set_homeobox.p.V|.3f}} | {{secondary:gene_set_homeobox.point.D|.3f}} ({{secondary:gene_set_homeobox.intervals.D.0|.3f}} to {{secondary:gene_set_homeobox.intervals.D.1|.3f}}) |
| GPCRs ({{secondary:gene_set_gpcrs.n_genes}}) | {{secondary:gene_set_gpcrs.point.rg_S|.3f}} ({{secondary:gene_set_gpcrs.intervals.rg_S.0|.3f}} to {{secondary:gene_set_gpcrs.intervals.rg_S.1|.3f}}) | {{secondary:gene_set_gpcrs.p.S|.3f}} | {{secondary:gene_set_gpcrs.point.rg_V|.3f}} ({{secondary:gene_set_gpcrs.intervals.rg_V.0|.3f}} to {{secondary:gene_set_gpcrs.intervals.rg_V.1|.3f}}) | {{secondary:gene_set_gpcrs.p.V|.3f}} | {{secondary:gene_set_gpcrs.point.D|.3f}} ({{secondary:gene_set_gpcrs.intervals.D.0|.3f}} to {{secondary:gene_set_gpcrs.intervals.D.1|.3f}}) |
| Nuclear hormone receptors ({{secondary:gene_set_nhrs.n_genes}}) | {{secondary:gene_set_nhrs.point.rg_S|.3f}} ({{secondary:gene_set_nhrs.intervals.rg_S.0|.3f}} to {{secondary:gene_set_nhrs.intervals.rg_S.1|.3f}}) | {{secondary:gene_set_nhrs.p.S|.3f}} | {{secondary:gene_set_nhrs.point.rg_V|.3f}} ({{secondary:gene_set_nhrs.intervals.rg_V.0|.3f}} to {{secondary:gene_set_nhrs.intervals.rg_V.1|.3f}}) | {{secondary:gene_set_nhrs.p.V|.3f}} | {{secondary:gene_set_nhrs.point.D|.3f}} ({{secondary:gene_set_nhrs.intervals.D.0|.3f}} to {{secondary:gene_set_nhrs.intervals.D.1|.3f}}) |
| Innexins ({{secondary:gene_set_innexins.n_genes}}) | {{secondary:gene_set_innexins.point.rg_S|.3f}} ({{secondary:gene_set_innexins.intervals.rg_S.0|.3f}} to {{secondary:gene_set_innexins.intervals.rg_S.1|.3f}}) | {{secondary:gene_set_innexins.p.S|.3f}} | {{secondary:gene_set_innexins.point.rg_V|.3f}} ({{secondary:gene_set_innexins.intervals.rg_V.0|.3f}} to {{secondary:gene_set_innexins.intervals.rg_V.1|.3f}}) | {{secondary:gene_set_innexins.p.V|.3f}} | {{secondary:gene_set_innexins.point.D|.3f}} ({{secondary:gene_set_innexins.intervals.D.0|.3f}} to {{secondary:gene_set_innexins.intervals.D.1|.3f}}) |

| Analysis with one positive class | Positive pairs | Relative gain | p |
| --- | --- | --- | --- |
| Transfer. The stable model scored on variable against none | | {{secondary:transfer.point.rg_T|.3f}} ({{secondary:transfer.intervals.rg_T.0|.3f}} to {{secondary:transfer.intervals.rg_T.1|.3f}}) | {{secondary:transfer.p.T|.3f}} |
| Developmentally dynamic against none | {{secondary:dynamic.n_positive}} | {{secondary:dynamic.point.rg_S|.3f}} ({{secondary:dynamic.intervals.rg_S.0|.3f}} to {{secondary:dynamic.intervals.rg_S.1|.3f}}) | {{secondary:dynamic.p.S|.3f}} |
| Taylor's wiring against none | {{secondary:taylor_wiring.n_positive}} | {{secondary:taylor_wiring.point.rg_S|.3f}} ({{secondary:taylor_wiring.intervals.rg_S.0|.3f}} to {{secondary:taylor_wiring.intervals.rg_S.1|.3f}}) | {{secondary:taylor_wiring.p.S|.3f}} |

**The baseline without contact areas needs care.** In ten simulated sets with no gene effect, scored with this baseline, H1 was declared in {{simx:summary.null_noarea.n_H1_supported}} and the mean relative gain for the "specified" class was {{simx:summary.null_noarea.mean_rg_S|.3f}}.

**By the number of animals with the synapse.** The mean score of the stable model with the true profiles minus its mean score with shuffled profiles, on confirmatory pairs.

| Animals with a synapse | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Pairs | {{secondary:by_n_datasets.0.n_pairs}} | {{secondary:by_n_datasets.1.n_pairs}} | {{secondary:by_n_datasets.2.n_pairs}} | {{secondary:by_n_datasets.3.n_pairs}} | {{secondary:by_n_datasets.4.n_pairs}} | {{secondary:by_n_datasets.5.n_pairs}} | {{secondary:by_n_datasets.6.n_pairs}} | {{secondary:by_n_datasets.7.n_pairs}} | {{secondary:by_n_datasets.8.n_pairs}} |
| Mean difference | {{secondary:by_n_datasets.0.mean_true_minus_shuffled|.4f}} | {{secondary:by_n_datasets.1.mean_true_minus_shuffled|.4f}} | {{secondary:by_n_datasets.2.mean_true_minus_shuffled|.4f}} | {{secondary:by_n_datasets.3.mean_true_minus_shuffled|.4f}} | {{secondary:by_n_datasets.4.mean_true_minus_shuffled|.4f}} | {{secondary:by_n_datasets.5.mean_true_minus_shuffled|.4f}} | {{secondary:by_n_datasets.6.mean_true_minus_shuffled|.4f}} | {{secondary:by_n_datasets.7.mean_true_minus_shuffled|.4f}} | {{secondary:by_n_datasets.8.mean_true_minus_shuffled|.4f}} |

**Reading.**

- **Without matching.** The variable model then trains on all its positive pairs. Its relative gain rises to {{secondary:without_matching.point.rg_V|.3f}}. Its gain in plain AUC is {{secondary:without_matching.point.gain_V|.4f}}, above the stable model's {{secondary:without_matching.point.gain_S|.4f}}. D stays above 0 on the relative scale.
- **Without contact areas.** The gains are larger, but this baseline is not a clean control. In simulated sets with no gene effect it still gave "H1 supported" in {{simx:summary.null_noarea.n_H1_supported}} of {{simx:summary.null_noarea.n}}, because the profiles predict how much two types touch.
- **Weak stable connections.** Only {{secondary:weak_stable.n_weak_S_confirmatory}} such pairs are among the confirmatory pairs. This analysis says nothing.
- **Gene sets.** Adhesion molecules, homeobox genes and nuclear hormone receptors each beat every shuffle for stable pairs. Adhesion molecules and homeobox genes also do so for variable pairs. Innexins help for neither class.
- **Transfer.** The stable model's gene part helps little in telling variable pairs from none.
- **Other classes.** The true profiles also help for developmentally dynamic pairs and for Taylor's wiring.
- **By the number of animals.** The lift from the true profiles is near zero for pairs wired in no animal or in one. It is uneven in between and largest for pairs wired in seven or eight.

## 6. The design as first frozen

The primary analysis of the Stage A protocol was run on the same material, for the record. It compares the gene model with the baseline model and has no shuffle reference. Development showed before the test that its gain does not need the true profiles, so it cannot be read as being about genes.

| | Stable | Variable |
| --- | --- | --- |
| AUC of the baseline model | {{stagea:point.auc_S_base|.3f}} | {{stagea:point.auc_V_base|.3f}} |
| AUC of the gene model | {{stagea:point.auc_S_gene|.3f}} | {{stagea:point.auc_V_gene|.3f}} |
| Δ | {{stagea:point.delta_S|.4f}} ({{stagea:intervals.delta_S.0|.4f}} to {{stagea:intervals.delta_S.1|.4f}}) | {{stagea:point.delta_V|.4f}} ({{stagea:intervals.delta_V.0|.4f}} to {{stagea:intervals.delta_V.1|.4f}}) |

Its D is {{stagea:point.D|.4f}} ({{stagea:intervals.D.0|.4f}} to {{stagea:intervals.D.1|.4f}}). By its own rules H1 is {{stagea:verdict.H1}}, H2 is {{stagea:verdict.H2}} and H3 is {{stagea:verdict.H3}}.

## 7. Checks on the numbers

- **Independent recomputation.** A separate language-model assistant, which saw neither the code nor the verdict file, recomputed the statistics of section 3 from the saved pair scores with its own script. All {{recheck:n_compared}} point values agree, with a largest difference of {{recheck:largest_abs_difference}}. Its own bootstrap put D between {{recheck:intervals.D.recheck.0|.3f}} and {{recheck:intervals.D.recheck.1|.3f}}. Files are in `results/recheck/`.
- **Reproduction on a second machine.** The test ran on a MacBook Air. The same code and data were then run on a Linux laptop in a scratch copy. Of {{repro:values_compared}} values in the verdict file, {{repro:values_that_differ}} differ. This is a reproduction and not a second test. Files are in `results/reproduction-laptop/`.
- **Pipeline gates.** G1 to G4 passed again with the final code on the day of the test, before the freeze. Gate G3 checks that no class of a confirmatory pair could be read before the test.

## 8. After the test

Everything in this section is **post hoc**. It was written and run after the test had been read, and it cannot change the verdicts.

### 8.1 The setting chosen by the true profiles

With the true profiles the stable model chose a setting that few shuffles chose (section 3). The permutation test is valid whatever each assignment chooses. The size of the gain could still owe something to the setting, so the true profiles and the same {{primary:k_shuffles}} shuffles were all run at one fixed setting.

| Fixed setting for the stable model | Reference AUC, S | Relative gain, S | p, S | Relative gain, V | D |
| --- | --- | --- | --- | --- | --- |
| The one the true profiles chose (γ {{posthoc:fixed_settings.S.chosen_by_true.0}}, λ {{posthoc:fixed_settings.S.chosen_by_true.1}}) | {{posthoc:fixed.chosen_by_true.point.auc_ref_S|.4f}} | {{posthoc:fixed.chosen_by_true.point.rg_S|.3f}} ({{posthoc:fixed.chosen_by_true.intervals.rg_S.0|.3f}} to {{posthoc:fixed.chosen_by_true.intervals.rg_S.1|.3f}}) | {{posthoc:fixed.chosen_by_true.p.S|.3f}} | {{posthoc:fixed.chosen_by_true.point.rg_V|.3f}} | {{posthoc:fixed.chosen_by_true.point.D|.3f}} ({{posthoc:fixed.chosen_by_true.intervals.D.0|.3f}} to {{posthoc:fixed.chosen_by_true.intervals.D.1|.3f}}) |
| The same γ with the λ most shuffles chose (γ {{posthoc:fixed_settings.S.true_gamma_usual_lambda.0}}, λ {{posthoc:fixed_settings.S.true_gamma_usual_lambda.1}}) | {{posthoc:fixed.true_gamma_usual_lambda.point.auc_ref_S|.4f}} | {{posthoc:fixed.true_gamma_usual_lambda.point.rg_S|.3f}} ({{posthoc:fixed.true_gamma_usual_lambda.intervals.rg_S.0|.3f}} to {{posthoc:fixed.true_gamma_usual_lambda.intervals.rg_S.1|.3f}}) | {{posthoc:fixed.true_gamma_usual_lambda.p.S|.3f}} | {{posthoc:fixed.true_gamma_usual_lambda.point.rg_V|.3f}} | {{posthoc:fixed.true_gamma_usual_lambda.point.D|.3f}} ({{posthoc:fixed.true_gamma_usual_lambda.intervals.D.0|.3f}} to {{posthoc:fixed.true_gamma_usual_lambda.intervals.D.1|.3f}}) |
| The one most shuffles chose (γ {{posthoc:fixed_settings.S.usual_for_shuffles.0}}, λ {{posthoc:fixed_settings.S.usual_for_shuffles.1}}) | {{posthoc:fixed.usual_for_shuffles.point.auc_ref_S|.4f}} | {{posthoc:fixed.usual_for_shuffles.point.rg_S|.3f}} ({{posthoc:fixed.usual_for_shuffles.intervals.rg_S.0|.3f}} to {{posthoc:fixed.usual_for_shuffles.intervals.rg_S.1|.3f}}) | {{posthoc:fixed.usual_for_shuffles.p.S|.3f}} | {{posthoc:fixed.usual_for_shuffles.point.rg_V|.3f}} | {{posthoc:fixed.usual_for_shuffles.point.D|.3f}} ({{posthoc:fixed.usual_for_shuffles.intervals.D.0|.3f}} to {{posthoc:fixed.usual_for_shuffles.intervals.D.1|.3f}}) |

For stable pairs the true profiles beat every shuffle at each fixed setting, so the existence of the gain does not depend on the setting. Its size does. The relative gain runs from {{posthoc:fixed.usual_for_shuffles.point.rg_S|.3f}} at the setting most shuffles chose to {{posthoc:fixed.chosen_by_true.point.rg_S|.3f}} at the one the true profiles chose. The first of these is the neutral row, because the second was picked for doing best with the true profiles on the development pairs. The baseline model alone does slightly worse at the smallest λ ({{posthoc:baseline_by_lambda.S.1e-05|.4f}}) than at the λ frozen for it ({{primary:baseline_model.point.auc_base_S|.4f}}).

### 8.2 One held-back type or two

| Confirmatory pairs with | Pairs | Stable pairs | Relative gain, S | p, S | Relative gain, V | p, V | D |
| --- | --- | --- | --- | --- | --- | --- | --- |
| One held-back type | {{posthoc:by_held_back_types.one_held_back_type.n_pairs}} | {{posthoc:by_held_back_types.one_held_back_type.n_S}} | {{posthoc:by_held_back_types.one_held_back_type.rg_S|.3f}} ({{posthoc:by_held_back_types.one_held_back_type.intervals.rg_S.0|.3f}} to {{posthoc:by_held_back_types.one_held_back_type.intervals.rg_S.1|.3f}}) | {{posthoc:by_held_back_types.one_held_back_type.p.S|.3f}} | {{posthoc:by_held_back_types.one_held_back_type.rg_V|.3f}} | {{posthoc:by_held_back_types.one_held_back_type.p.V|.3f}} | {{posthoc:by_held_back_types.one_held_back_type.D|.3f}} ({{posthoc:by_held_back_types.one_held_back_type.intervals.D.0|.3f}} to {{posthoc:by_held_back_types.one_held_back_type.intervals.D.1|.3f}}) |
| Two held-back types | {{posthoc:by_held_back_types.two_held_back_types.n_pairs}} | {{posthoc:by_held_back_types.two_held_back_types.n_S}} | {{posthoc:by_held_back_types.two_held_back_types.rg_S|.3f}} ({{posthoc:by_held_back_types.two_held_back_types.intervals.rg_S.0|.3f}} to {{posthoc:by_held_back_types.two_held_back_types.intervals.rg_S.1|.3f}}) | {{posthoc:by_held_back_types.two_held_back_types.p.S|.3f}} | {{posthoc:by_held_back_types.two_held_back_types.rg_V|.3f}} | {{posthoc:by_held_back_types.two_held_back_types.p.V|.3f}} | {{posthoc:by_held_back_types.two_held_back_types.D|.3f}} ({{posthoc:by_held_back_types.two_held_back_types.intervals.D.0|.3f}} to {{posthoc:by_held_back_types.two_held_back_types.intervals.D.1|.3f}}) |

The true profiles help in both groups. With two held-back types there are only {{posthoc:by_held_back_types.two_held_back_types.n_S}} stable pairs, and the interval of D is too wide to say which class gains more.

### 8.3 Which class gains more, measure by measure

| Measure | Kind | Stable | Variable | Larger |
| --- | --- | --- | --- | --- |
| Relative gain, confirmatory pairs | {{scale:rows.primary_relative.kind}} | {{scale:rows.primary_relative.stable|.3f}} | {{scale:rows.primary_relative.variable|.3f}} | {{scale:rows.primary_relative.larger}} |
| Gain in AUC, confirmatory pairs | {{scale:rows.primary_plain.kind}} | {{scale:rows.primary_plain.stable|.4f}} | {{scale:rows.primary_plain.variable|.4f}} | {{scale:rows.primary_plain.larger}} |
| Relative gain, pairs of two held-back types | {{scale:rows.two_test_types_relative.kind}} | {{scale:rows.two_test_types_relative.stable|.3f}} | {{scale:rows.two_test_types_relative.variable|.3f}} | {{scale:rows.two_test_types_relative.larger}} |
| Gain in AUC, pairs of two held-back types | {{scale:rows.two_test_types_plain.kind}} | {{scale:rows.two_test_types_plain.stable|.4f}} | {{scale:rows.two_test_types_plain.variable|.4f}} | {{scale:rows.two_test_types_plain.larger}} |
| Relative gain, without matching | {{scale:rows.without_matching_relative.kind}} | {{scale:rows.without_matching_relative.stable|.3f}} | {{scale:rows.without_matching_relative.variable|.3f}} | {{scale:rows.without_matching_relative.larger}} |
| Gain in AUC, without matching | {{scale:rows.without_matching_plain.kind}} | {{scale:rows.without_matching_plain.stable|.4f}} | {{scale:rows.without_matching_plain.variable|.4f}} | {{scale:rows.without_matching_plain.larger}} |
| Gene model against baseline, Stage A | {{scale:rows.stage_a_plain.kind}} | {{scale:rows.stage_a_plain.stable|.4f}} | {{scale:rows.stage_a_plain.variable|.4f}} | {{scale:rows.stage_a_plain.larger}} |

Stable pairs gain more in all {{scale:n_relative_rows}} relative comparisons and in {{scale:n_plain_rows_stable_larger}} of the {{scale:n_plain_rows}} comparisons in plain AUC. The rows are not independent. The relative rows share one estimate for stable pairs, because matching never removes a stable pair, and the pairs of two held-back types are part of the confirmatory pairs. The Stage A row does not isolate genes (section 6). The relative scale was the planned one. Its direction is not a property of the data alone, because stable pairs start from an AUC near {{primary:point.auc_ref_S|.2f}} and variable pairs from one near {{primary:point.auc_ref_V|.2f}}.

### 8.4 Would one propensity give the same picture?

Classes were simulated from a single propensity per pair. It is the sum of a contact term, one planted gene rule and a factor that no feature knows. In each of eight animals the synapse appears by chance with that propensity. A pair is "stable" if wired in at least seven animals, "none" if in no animal and "variable" otherwise. The gene rule is the same for every pair, so nothing specifies "stable" pairs separately. The frozen pipeline was then run on these classes with the lighter settings of the gate simulations, which are 39 shuffles, 2 repeats and 300 resamples. The strengths were chosen after the test, so that the gain for "stable" pairs would be near the one observed. That match is by construction. What the simulation adds is what happens to "variable" pairs and to D.

| Simulated condition | Sets | Rule known exactly, S | Rule known exactly, V | Recovered relative gain, S | Recovered relative gain, V | Mean D | D above 0 | H2 declared | V significant |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| One propensity, strength 0.75 | {{prop:summary.one_propensity_0.75.n}} | {{prop:summary.one_propensity_0.75.mean_oracle_rg_S|.2f}} | {{prop:summary.one_propensity_0.75.mean_oracle_rg_V|.2f}} | {{prop:summary.one_propensity_0.75.mean_rg_S|.3f}} | {{prop:summary.one_propensity_0.75.mean_rg_V|.3f}} | {{prop:summary.one_propensity_0.75.mean_D|.3f}} | {{prop:summary.one_propensity_0.75.n_D_positive}} | {{prop:summary.one_propensity_0.75.n_H2_supported}} | {{prop:summary.one_propensity_0.75.n_p_V_at_most_0.05}} |
| One propensity, strength 0.90 | {{prop:summary.one_propensity_0.90.n}} | {{prop:summary.one_propensity_0.90.mean_oracle_rg_S|.2f}} | {{prop:summary.one_propensity_0.90.mean_oracle_rg_V|.2f}} | {{prop:summary.one_propensity_0.90.mean_rg_S|.3f}} | {{prop:summary.one_propensity_0.90.mean_rg_V|.3f}} | {{prop:summary.one_propensity_0.90.mean_D|.3f}} | {{prop:summary.one_propensity_0.90.n_D_positive}} | {{prop:summary.one_propensity_0.90.n_H2_supported}} | {{prop:summary.one_propensity_0.90.n_p_V_at_most_0.05}} |
| One propensity, no gene rule | {{prop:summary.one_propensity_no_genes.n}} | {{prop:summary.one_propensity_no_genes.mean_oracle_rg_S|.2f}} | {{prop:summary.one_propensity_no_genes.mean_oracle_rg_V|.2f}} | {{prop:summary.one_propensity_no_genes.mean_rg_S|.3f}} | {{prop:summary.one_propensity_no_genes.mean_rg_V|.3f}} | {{prop:summary.one_propensity_no_genes.mean_D|.3f}} | {{prop:summary.one_propensity_no_genes.n_D_positive}} | {{prop:summary.one_propensity_no_genes.n_H2_supported}} | {{prop:summary.one_propensity_no_genes.n_p_V_at_most_0.05}} |
| A rule for stable pairs only, strength 0.75 (section 4) | {{simx:summary.s_only_0.75.n}} | {{simx:summary.s_only_0.75.mean_oracle_rg_S|.2f}} | {{simx:summary.s_only_0.75.mean_oracle_rg_V|.2f}} | {{simx:summary.s_only_0.75.mean_rg_S|.3f}} | {{simx:summary.s_only_0.75.mean_rg_V|.3f}} | {{simx:summary.s_only_0.75.mean_D|.3f}} | | {{simx:summary.s_only_0.75.n_H2_supported}} | {{simx:summary.s_only_0.75.n_p_V_at_most_0.05}} |
| A rule for stable pairs only, strength 0.90 (section 4) | {{simx:summary.s_only_0.90.n}} | {{simx:summary.s_only_0.90.mean_oracle_rg_S|.2f}} | {{simx:summary.s_only_0.90.mean_oracle_rg_V|.2f}} | {{simx:summary.s_only_0.90.mean_rg_S|.3f}} | {{simx:summary.s_only_0.90.mean_rg_V|.3f}} | {{simx:summary.s_only_0.90.mean_D|.3f}} | | {{simx:summary.s_only_0.90.n_H2_supported}} | {{simx:summary.s_only_0.90.n_p_V_at_most_0.05}} |
| The test, for comparison | | | | {{primary:point.rg_S|.3f}} | {{primary:point.rg_V|.3f}} | {{primary:point.D|.3f}} | | | |

"V significant" counts the sets in which the true profiles beat the shuffles for "variable" pairs at p at most 0.05.

**One shared propensity can produce the contrast the test found.** With one rule acting on all pairs, D was above 0 in every set and H2 was declared in {{prop:summary.one_propensity_0.75.n_H2_supported}} of {{prop:summary.one_propensity_0.75.n}} and {{prop:summary.one_propensity_0.90.n_H2_supported}} of {{prop:summary.one_propensity_0.90.n}} sets. A rule for stable pairs only gives a D of similar size. So D cannot tell the two apart, and a shared rule plus an extra rule for stable wiring would fit as well.

**Why the share is small for variable pairs.** Two things make it so.

- **Chance.** Chance decides which pairs with low or middling odds get a synapse. Most of the errors left for "variable" pairs then cannot be removed by contact or genes. Even the exact rule removes only {{prop:summary.one_propensity_0.75.mean_oracle_rg_V|.2f}} of them, against {{prop:summary.one_propensity_0.75.mean_oracle_rg_S|.2f}} for "stable" pairs.
- **Matching.** The planned design trains the variable model on as many positive pairs as the stable model has, and there are {{primary:class_counts_all.V}} variable pairs against {{primary:class_counts_all.S}} stable ones. In the test, the relative gain for variable pairs rose from {{primary:point.rg_V|.3f}} to {{secondary:without_matching.point.rg_V|.3f}} without matching.

**What does separate the two readings.** A rule for stable pairs only almost never made the "variable" contrast significant ({{simx:summary.s_only_0.75.n_p_V_at_most_0.05}} of {{simx:summary.s_only_0.75.n}} sets at strength 0.75 and {{simx:summary.s_only_0.90.n_p_V_at_most_0.05}} of {{simx:summary.s_only_0.90.n}} at 0.90). One propensity did so in {{prop:summary.one_propensity_0.75.n_p_V_at_most_0.05}} of {{prop:summary.one_propensity_0.75.n}} and {{prop:summary.one_propensity_0.90.n_p_V_at_most_0.05}} of {{prop:summary.one_propensity_0.90.n}} sets. In the test it was significant. This argues against a rule for stable wiring only. It does not argue against an extra one.

**Where one propensity fails.** The simulation shows that one propensity is sufficient for the contrast. It is not a full account of the worm.

- **Variable pairs are ordered too well.** Its reference model orders "variable" pairs with an AUC of {{prop:summary.one_propensity_0.75.mean_auc_ref_V|.2f}}, against {{primary:point.auc_ref_V|.2f}} in the test. For "stable" pairs the two agree ({{prop:summary.one_propensity_0.75.mean_auc_ref_S|.2f}} against {{primary:point.auc_ref_S|.2f}}). The gate simulations, which gave variable pairs their own weaker dependence on contact, matched the test better on this figure ({{simx:summary.s_only_0.75.mean_auc_ref_V|.2f}}).
- **Too few connections appear in few animals.** Among real pairs with a synapse in at least one animal, {{counts:real.share_of_wired_pairs_in_1_to_3_animals|.0f%}}% have it in one to three animals and {{counts:real.share_of_wired_pairs_in_4_to_6_animals|.0f%}}% in four to six. The simulation gives {{counts:simulated.one_propensity_0.75.share_of_wired_pairs_in_1_to_3_animals|.0f%}}% and {{counts:simulated.one_propensity_0.75.share_of_wired_pairs_in_4_to_6_animals|.0f%}}%.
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
