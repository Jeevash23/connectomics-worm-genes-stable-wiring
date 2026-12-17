# Data

This folder holds the list of the study's third-party inputs and the tables the study derived from them. The third-party files themselves are not in the repository.

## Third-party inputs

`raw/MANIFEST.json` lists every input file with its size and SHA-256. It was written when the files were fetched on 28 November 2026, and it is pinned by the freeze record (`FROZEN.md`, Stage A). Every file comes from a public GitHub repository at a fixed commit.

| Source | What the study uses | Files | Bytes | Commit | Licence stated by the source |
| --- | --- | --- | --- | --- | --- |
| Witvliet et al. 2021, `github.com/dwitvliet/nature2021` | The authors' class of every cell-to-cell connection, the synapse list of the eight animals, contact matrices and the cell table | 32 | 8,379,572 | `0646af9d25896ae660f97d462eab2d67282f5625` | none stated |
| Taylor et al. 2021 (CeNGEN), `github.com/cengenproject/connectivity_analysis` | Expression per neuron type, six gene sets, the list of nerve ring neuron types, and the Taylor wiring and contact matrices | 20 | 27,221,666 | `558d83285ae912d9599bee13991556bf8e5c245a` | MIT |

```bash
python code/tools/fetch_inputs.py            # about 36 MB, 52 files, into data/raw/<source>/
python code/tools/fetch_inputs.py --check    # what is present and correct, without downloading
```

**Why the files are not here.** The Witvliet repository states no licence, so its files are not ours to pass on. The CeNGEN repository is under the MIT licence and could be included, but it is 27 MB and is fetched unchanged from the same commit, so it is left out to keep the repository small. All 52 files were fetched again from both commits on 16 December 2026 by `code/tools/fetch_inputs.py`, and every one matched the manifest.

**The study's own fetch script.** `code/fetch_data.py` is the script that fetched the files and wrote the manifest. It is pinned and kept as it was. Running it again would overwrite `raw/MANIFEST.json` with a new time stamp, so use `code/tools/fetch_inputs.py`, which checks every digest and never writes the manifest.

## Tables derived by the study

`derived/types.tsv` (the 74 neuron types with their class and their side of the split), `derived/pairs_features.tsv` (the 3,304 touching pairs with the baseline's features) and `derived/unmapped_cells.txt` (cells that map to no type) were written by `code/run_stage.py selfcheck` from the inputs above. The first two are pinned in `FROZEN.md`. They and the outputs in `../results/` contain numbers derived from the two sources, such as contact areas, synapse counts and the authors' classes. Please cite Witvliet et al. 2021 and Taylor et al. 2021 when you use them.

- Witvliet D, et al. Connectomes across development reveal principles of brain maturation. Nature 596, 257 to 261 (2021). doi:10.1038/s41586-021-03778-8
- Taylor SR, et al. Molecular topography of an entire nervous system. Cell 184, 4329 to 4347 (2021). doi:10.1016/j.cell.2021.06.023
