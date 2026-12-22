# Gene expression and the stable and variable wiring of the *C. elegans* nerve ring

A checked report with code, frozen records and results, by Richard Jeevash (independent researcher, jeevash@richardjeevash.com).

This is not a paper. The result is modest, and the study's main contrast cannot tell two explanations apart. So the work is released as a report that anyone can check, with every file the test read and every output it wrote. The full report is `REPORT.md`. `report.pdf` is the same report set as a paper, with neutral wording in place of the study's working words. Since release v1.1 it also states the hypotheses in words, describes the method in full, cites earlier studies and corrects some wording (`HISTORY.md`). No result differs between the two. It is also at https://richardjeevash.com/research-worm-genes-stable-wiring.html. Release v1.1 is archived at Zenodo as doi:10.5281/zenodo.25538092, and release v1.0 as doi:10.5281/zenodo.25366085.

## The question

Witvliet et al. 2021 reconstructed the nerve rings of eight genetically identical worms from birth to adulthood. They sorted each connection as stable (present in nearly every animal), developmentally dynamic or variable. Taylor et al. 2021 measured gene expression in every neuron type.

The study asks two things. Among neuron types that touch, does gene expression help to predict which pairs form a synapse, on neuron types the model has never seen? Does it help for the stable connections and not for the variable ones?

**The design in brief.** 74 neuron types and the 3304 ordered pairs of them that touch in the adult. Half the types were held back by a hash of their names, and the wiring of every pair with a held-back type stayed sealed until the test. A kernel ridge model scored each pair, once with the true expression profiles and once with each of 200 assignments shuffled between types of the same cell class. The gain is how much better the true profiles do than the shuffles. The main hypothesis (H2) was that the gain, measured as the share of remaining ordering errors removed, is larger for stable pairs than for variable pairs.

## What it found

All results below are prospective. They come from one run of the frozen test on 29 November 2026.

1. **Genes help, for stable and for variable wiring (H1 supported).** With the true profiles the model predicted the wiring of held-back types better than with any of the 200 shuffles. That held for stable pairs and for variable pairs (permutation p 0.005 for each, the smallest value 200 shuffles allow). It is beyond the contact features, cell class and type identity held by the baseline.
2. **The planned contrast favours stable wiring (H2 supported by its rule).** The true profiles removed 23% of the ordering errors left by the shuffled profiles for stable pairs, and 1.6% for variable pairs. The difference D is 0.21 (0.09 to 0.31). In plain AUC the gains are 0.0070 and 0.0028.
3. **Genes do not leave variable wiring to chance (H3 not established).** Genes help for variable pairs too.

## Limits

These matter as much as the findings.

- **The main contrast cannot tell one shared rule from a separate rule for stable wiring.** A post hoc simulation with one gene-shaped propensity for all pairs gave D above 0 in every set that had a gene rule. A rule for stable wiring only is disfavoured, because in simulations such a rule almost never made the variable contrast significant, and in the test it was. The data cannot separate one shared propensity from a shared rule plus an extra rule for stable wiring.
- **The direction depends on the scale.** Without matching, variable pairs gain more in plain AUC (0.0123 against 0.0070). Stable pairs start from an AUC near 0.97 and variable pairs from one near 0.82, so a relative scale and a plain scale can disagree.
- **The design failed its power gate before the test.** With a planted rule of strength 0.50 it declared H1 in 15 of 20 simulated sets and H2 in 4, where the gate asked for 16 of 20 for each. The protocol's fallback was taken and the author chose to run the test as designed.
- **The size of the gain depends on the model's setting (post hoc).** At the setting most shuffles chose, the relative gain for stable pairs is 0.034, against 0.226 in the test. The true profiles beat every shuffle at each setting tried.
- **The classes are partly defined by strength.** The authors' script places very weak connections in the variable class and calls a connection stable when it is present in at least seven of the eight animals. So stable against variable is in part strong against weak.
- **Variable labels are less certain.** A pair counted as having no synapse might form a variable one in a ninth animal.
- **Small material.** One species, one brain region, 74 neuron types. Related types sit on both sides of the split. The intervals do not refit the models and are somewhat too narrow.
- **What H1 means.** Similar expression predicting the partners of an unseen type can work through shared neighbourhood or lineage. It does not show adhesion codes.

Section 9 of `REPORT.md` lists every limit.

## How the study was run

The study ran on 28 and 29 November 2026. The design failed its power gate before the test, and the author chose to run the test anyway.

- **The freezes.** The protocol was frozen (Stage A) before any wiring class was read. Code, split, gate outputs and choices were frozen (Stage B) before the test. `FROZEN.md` gives the digests.
- **Three amendments before the test.** The first two changed the measure after development runs, before any class of a held-back pair was read. Development had shown that the first design's gain did not need the true profiles. `AMENDMENTS.md` gives each change and its reason.
- **The design as first frozen** was also run on the test material and is reported in section 6 of `REPORT.md`. By its own rules it gives H1 supported and H2 contradicted. It cannot be read as being about genes, because its gain did not need the true profiles.
- **Reviews and checks.** A separate reviewer read the design and code before the freeze (`REVIEW-before-freeze.md`). A second reviewer read the finished report, and the report was corrected (`REVIEW-of-report.md`). A separate checker that saw neither the code nor the verdict file recomputed the headline numbers from the saved scores with its own script (22 values, largest difference 0.0, `results/recheck/`). The test was reproduced on a second machine (88 values, 0 differ, `results/reproduction-laptop/`). That is a reproduction and not a second test.
- **The full log of decisions** is `DECISIONS.md`, and `HISTORY.md` gives the dated sequence.

**Two working words in the frozen files.** Files pinned by the freeze record are released byte for byte, so they keep the words of the study's notes. In them "the hub" is the study's coordinating session and "the owner" is the author. Files that are not pinned use neutral words, and `REDACTIONS.md` lists every such change.

## An exploratory look after the test

After the test, the author asked whether a simple law lies behind the wiring. An exploratory look at single cells, using no genes, was run with its questions written into the script before the first run (`code/explore_laws.py`, then `code/explore_laws_checks.py`, outputs in `results/posthoc/laws_*.json`). It gave clues about contact and chance, not findings, and `REPORT.md` does not use it. One clue was that the left and right copies of a connection are more alike than chance in young animals. It was taken up as a separate study with its own frozen protocol, released as `connectomics-wiring-regularity-across-age`.

## Layout

| Path | Contents |
| --- | --- |
| `PROTOCOL.md`, `AMENDMENTS.md` | The frozen plan and its three dated amendments |
| `FROZEN.md` | The freeze record. SHA-256 of every file frozen at Stage A and Stage B, of the test outputs as they came back, and of the files added after |
| `REVIEW-before-freeze.md`, `REVIEW-of-report.md` | The two reviews and what was done about each finding |
| `DECISIONS.md`, `HISTORY.md` | The decisions taken during the study with their reasons, and a short dated sequence |
| `REPORT.md`, `REPORT.template.md` | The report, written into the template from the saved outputs by `code/make_report_v2.py` |
| `code/c4/` | Data loading, the split, the model and the Stage A design |
| `code/run_stage.py` | Every stage of the study (gates, development, simulations, freeze, test, secondary analyses) |
| `code/` (other scripts) | Extra simulations, post hoc and exploratory scripts, the report scripts and the original fetch script |
| `code/tools/` | Written for this release. `verify_release.py`, `fetch_inputs.py` and `compare_primary.py` |
| `data/raw/MANIFEST.json` | The pinned list of third-party inputs. The inputs are fetched, see `data/README.md` |
| `data/derived/` | The neuron types, the touching pairs with their features, and the unmapped cells |
| `results/` | Every saved output (see below) |
| `run_on_mac.sh` | The pinned launcher the test and the secondary analyses ran through |
| `requirements.txt`, `requirements-lock.txt` | The packages pinned at the freeze, and the full environment of the laptop runs |
| `REDACTIONS.md` | Every file that differs from the study's own copy, and why |

**Results by folder.**

| Folder | Label | Made by |
| --- | --- | --- |
| `results/test/` | Prospective. The test and the secondary analyses, read-only in the study | `run_stage.py test`, `run_stage.py secondary` |
| `results/dev/` | Gates, development runs and simulated controls before the freeze. Tuning, not results | `run_stage.py selfcheck`, `dev`, `sim`, `freeze`, `sim_extra.py`, `explore_power.py` |
| `results/recheck/` | An independent recomputation of the headline numbers | `results/recheck/recheck.py` |
| `results/reproduction-laptop/` | The test run again on a second machine, as a reproduction | `run_stage.py test` in a scratch copy |
| `results/posthoc/` | Post hoc analyses (`settings_check`, `propensity_*`, `scale_table`) and the exploratory look (`laws_*`) | `posthoc_*.py`, `explore_laws*.py` |

## Requirements

- Python 3.9 or 3.11 with NumPy 1.26.4, SciPy 1.13.1 and pandas 2.2.3 (`requirements.txt`). Other versions were not tried. The test ran with Python 3.9.6 on an ARM MacBook Air, and the reproduction with Python 3.11.17 on an x86 Linux laptop. Both gave the same values.
- About 36 MB of third-party downloads for anything that reads the inputs.
- A few GB of memory. The primary test took about 11 minutes on three cores and the secondary analyses about an hour. The simulated controls take longer.

## Reproducing

**Set up.**

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
```

**Check the repository against the freeze record.** It reports every pinned file as matching, and the third-party inputs as still to fetch.

```bash
python code/tools/verify_release.py
```

**Check the report against the saved outputs.** This needs only Python. It fills the template from the outputs again and compares the result with `REPORT.md`.

```bash
python code/make_report_v2.py --check
```

**Recompute the headline numbers independently.** The checker reads only the saved scores, not the study's code, and writes `recheck_results.json` into the current folder. Compare it with `results/recheck/recheck_results.json`.

```bash
python results/recheck/recheck.py
```

**Fetch the third-party inputs** at their pinned commits and check every digest.

```bash
python code/tools/fetch_inputs.py
python code/tools/verify_release.py --data
```

**Reproduce the test, in a copy only.** The held-back neuron types are spent, so a new run is a reproduction and not a new test. The test refuses to run while `results/test/primary.json` exists, and several stages overwrite pinned files in `results/dev/`. So work in a copy of the repository.

```bash
cp -r . ../c4-copy && cd ../c4-copy
mv results/test results/test-published
python code/run_stage.py test 3
python code/tools/compare_primary.py results/test/primary.json results/test-published/primary.json
```

The last line compares every value of the new verdict file with the published one, apart from the run record and the run time. The study's own reproduction gave 88 values, 0 differ. The other stages (`selfcheck`, `dev`, `sim`, `secondary`) are listed at the top of `code/run_stage.py`.

## What is frozen

- `FROZEN.md` pins 27 files. `python code/tools/verify_release.py` checks every one of them, and all are byte-identical here.
- `results/test/` holds the five test outputs exactly as they came back. The test ran once and is never run again on this material.
- The held-back neuron types are spent. Any new analysis of this material is post hoc.
- `DECISIONS.md` quotes short digests of the two exploratory scripts, written before they ran. Both scripts are byte-identical here, and the verify script checks them.

## Licences and data

- **Code.** MIT licence (`LICENSE`).
- **The study's own documents and outputs** (protocol, amendments, reviews, report and results). CC BY 4.0.
- **Third-party data** are not redistributed here. They keep their own terms, listed in `data/README.md`. The Witvliet et al. repository states no licence. Please cite Witvliet et al. 2021 and Taylor et al. 2021 when you use the data or the derived tables.

## Use of language-model assistants

Language-model assistants helped with the code and the writing of this work, under the author's direction. Every reported result comes from the saved study outputs. The author takes full responsibility for the work.

How they were used in this study is set out above under "How the study was run".

## Citation

Please cite the report (https://richardjeevash.com/research-worm-genes-stable-wiring.html) and this repository or its Zenodo archive (doi:10.5281/zenodo.25538092). `CITATION.cff` has the details.
