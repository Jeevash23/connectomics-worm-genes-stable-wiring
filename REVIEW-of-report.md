# Review of the report, 29 November 2026

After the report was first written, a second reviewer (a language-model assistant with no part in the design or the analysis) read `REPORT.md`, the amendments, the two post hoc scripts and their outputs, and the frozen code. It changed nothing. It found no coding fault that would make D positive by itself, and its tallies matched the tables. Below are its findings, most serious first, and what the coordinating assistant did about each. The report as first written is not kept in this folder. The corrected one is `REPORT.md`.

| No. | Finding | Kind | What was done |
| --- | --- | --- | --- |
| 1 | Section 4 said the design is stricter on H2 than its rule says. Section 8.4 shows that this holds only if an equal effect means an equal share of errors removed. With one gene effect on the odds of every pair, D leans strongly positive | Error | Section 4 rewritten. It now says that Amendment 3's statement holds only under the first meaning |
| 2 | The one-propensity simulation orders variable pairs far better than the test does, and the report compared two unlike figures | Overstatement, missing caveat | Section 8.4 now compares like with like and says the simulation is not a full account. A count of animals per connection was added (`results/posthoc/propensity_counts.json`) and shows a second misfit |
| 3 | The explanation of the small share for variable pairs named chance only. Matching is the second cause, and "any predictor" was wrong | Error, overstatement | Rewritten with both causes |
| 4 | "Nothing here needs a separate rule for stable wiring" was too strong. D cannot tell one shared rule from a shared rule plus an extra one | Overstatement | Replaced throughout by the weaker statement |
| 5 | The report undersold the variable-pair result. A rule for stable pairs only almost never made the variable contrast significant in the simulations, and in the test it was significant | Missing point | Added to "In short" and to section 8.4 |
| 6 | "D positive in 20 of 20" used point estimates, not the test's own rule | Overstatement, mild | The count of sets with H2 declared is now given beside it, and the report says the strengths were chosen after the test |
| 7 | "Run unchanged" hid that the simulation used the lighter settings of the gates | Missing caveat | Stated in section 8.4 |
| 8 | The eight brains are a developmental series, not replicates | Missing caveat | Stated in section 8.4 |
| 9 | Section 8.1 showed that the gain exists at every setting, but its size depends strongly on the setting | Overstatement | Rewritten. The yardstick in section 4 now carries the same caution |
| 10 | The tally of which class gains more counted rows that are not independent, and used the Stage A row although it does not isolate genes | Overstatement, inconsistency | The Stage A sentence was taken out of "In short". Section 8.3 says the rows are not independent |
| 11 | Missing limits. What the shuffles test, related neuron types on both sides of the split, and both p-values sitting at the smallest value 200 shuffles allow. "In short" gave relative gains only | Missing caveats | Added to sections 3 and 9. Plain gains are now in "In short" |
| 12 | Small wording points | Wording | Taken |

**The reviewer's overall judgement.** The prospective part of the summary was honest. The reading went further than the evidence, by turning "cannot be told apart" into a preferred account, and at the same time undersold the one result that does discriminate. The summary it proposed is the one the report now gives. Expression carries information for both classes. The contrast cannot separate one shared propensity from an extra rule for stable wiring. A rule for stable wiring alone is disfavoured.

**Not done.** The reviewer noted that no analysis leaves out one family of related neuron types at a time. That would be a further post hoc analysis and is left for the author to ask for.
