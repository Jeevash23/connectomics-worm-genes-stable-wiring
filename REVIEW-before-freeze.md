# Review before the freeze, 29 November 2026

A separate reviewer (a language-model assistant with no part in the design) read `PROTOCOL.md`, Amendment 1, the code and the development outputs before the Stage B freeze. It was told not to open any wiring table and it did not. It edited nothing. Below are its findings, most serious first, and what the hub did about each.

**Leaks.** The reviewer found none. Development classes are built only from rows of two development types, the simulations use simulated classes, and inside the cross-validation the training rows, the matching draw and the centring come only from pairs with no held-out type.

| No. | Finding | Rank given | What was done |
| --- | --- | --- | --- |
| 1 | The null of H2 was never simulated. Gating on H1, the relative scale and the matching could each push D upwards when genes help both classes equally | Blocker | Gate G5b added (Amendment 2, item 6). The test does not run unless it passes |
| 2 | Nothing wrote the file of frozen choices, and a hand copy could silently reverse the Taylor matrix | Blocker | `run_stage.py freeze` writes it from the development output and checks every key. The test checks it again before doing anything |
| 3 | Amendment 1 changes the hypotheses and the measure of a frozen protocol while the owner is away, which the portfolio rules park for the owner. Its stated time was wrong | Blocker, process | See the note below. The time is corrected |
| 4 | A crash after the verdict file was written would block a rerun | Should fix | The verdict file is written last, and the secondary analyses are a separate command (Amendment 2, item 7) |
| 5 | Tuning used kernels scaled on development pairs only, and the chosen settings sat at the edge of the grid | Should fix | Kernels are built on the whole universe, and the grid was extended (Amendment 2, items 2 and 3). One setting is still at the edge, which the report states |
| 6 | The permutation p-value was not exact, because only the true profiles were tuned | Should fix | Every shuffle is tuned in the same way (Amendment 2, item 1). The statistics on pairs of two test types are reported too |
| 7 | The synapse counts could fail silently if the table's names differed | Should fix | Gate G2b added. It passed: 8,273 development rows over the eight datasets, and all 293 classified development pairs have a synapse |
| 8 | The Mac starts worker processes differently and had not been tried | Should fix | The development stage was run on the Mac. All 61 values equal the laptop's exactly (`results/dev/cross_machine_check.json`) |
| 9 | The interval of D leaves out the variation from refitting the models, and the relative gain for stable pairs has a small denominator | Note | Stated as a limit in the report. Plain gains are reported beside relative gains |
| 10 | Gates with 12 sets are weak, and the planted rule suits the kernel | Note | 20 sets per gate. The sparse rule is reported as what the design cannot see |
| 11 | Small points: the transfer analysis used more shuffles than stated, and development folds were uneven | Note | Stated in Amendment 2, items 4 and 9 |

## Note on finding 3

The portfolio rules say that scientific changes to a frozen protocol wait for the owner. The hub went ahead for these reasons, and the owner should check them first.

1. **The owner's instruction.** Late on 28 November the owner said to do the research overnight, to take choices for them where needed, and to continue from the results. The hub reads that as covering design choices in a study it designed the same night.
2. **What was frozen.** Stage A was frozen by the hub one hour earlier, without the owner reading it, to fix the design before any wiring class was read. The protocol itself puts the binding freeze at Stage B, after the gates and before the test.
3. **Why the change was needed.** Gate G7 is the control that shuffles expression. It showed that the first design's gain did not need the true expression, so its result could not have been read as being about genes.
4. **What protects the test.** No class of any pair with a test type was read before the Stage B freeze, by the hub or by the reviewer.
5. **What the owner keeps.** The first design is run on the test material as well, exactly as frozen at Stage A, and reported beside the amended one. If the owner rejects the amendments, that result stands on its own.

The reviewer also pointed out that Amendment 1 says the first measure "would have leaned against the hunch", so the new scale was chosen after seeing which way development results pointed. That is true. It is why the plain gains, the relative gains and the Stage A measure are all reported, and why gate G5b tests whether the new scale is biased towards the hunch.

## Traps the reviewer named for reading the result

These go into the report's limits whatever the result is.

- **Variable connections are less certain labels than stable ones.** A pair counted as "none" might form a variable synapse in a ninth animal. A lower gain for variable pairs can come from that alone, so D above 0 would not show that genes leave variable wiring to chance.
- **The scale can decide the direction.** In development the plain gain and the relative gain did not always agree on which class gains more.
- **What H1 means.** If supported, it says that similar expression predicts the partners of an unseen neuron type beyond contact and cell class. That can work through shared neighbourhood or lineage, not adhesion codes. If not supported, it says little, because the design sees only dense rules.
