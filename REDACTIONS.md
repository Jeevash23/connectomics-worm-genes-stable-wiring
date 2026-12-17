# Redactions and changes

Every file in this repository is a byte-for-byte copy of the study's file, except those listed here. Nothing listed here changes a number or a scientific statement. `python code/tools/verify_release.py` checks every pinned file against `FROZEN.md` and every edited file against this list.

## Files pinned by the freeze record

All 27 files pinned in `FROZEN.md` are released byte for byte, with the digests given there. So are `FROZEN.md` itself and the two exploratory scripts whose short digests `DECISIONS.md` quotes. None of them is redacted.

## Files edited for release

These files are not pinned by any freeze record. Working words of the study's notes were replaced by neutral wording, paths on the study's computers were made relative, and references to files outside the release are marked as such.

| File | What changed | SHA-256 of the study's file | SHA-256 of the released copy |
| --- | --- | --- | --- |
| `DECISIONS.md` | internal process wording replaced by neutral wording (17); reference to a file outside the release marked as such (3); path in a home folder of the second computer (1) | `495028c12a60d800def5f6e21636e0c611645910ab64e9a5f8fecc7b0df22c18` | `403647a82a1a5ed541b24f5a1dd6d2b95f38b00dc6a8ddaa877720d4e059ffc6` |
| `REPORT.template.md` | internal process wording replaced by neutral wording (8); personal device wording made general (1) | `83c45af3ee0844adc5e539cc9a17e6434feb4e09e88262a697ec98b9b02cd976` | `97d23b78113d2b056249b60671f11aa125ecd407d3cffa1970f4dca10e9a4277` |
| `REVIEW-of-report.md` | internal process wording replaced by neutral wording (2) | `c2908ca91ffc0cf0986072d65592da5c39e59c6be892ec411f3da8cef82e9319` | `c266e76d5689e28185e82ff3de1d98745b32f8000c30497c01ff450aab4abd62` |
| `results/recheck/recheck.py` | absolute path of the study folder replaced by a path relative to the script (1); scratch path of a language-model assistant session replaced by the current folder (1) | `ea7007c1f0862a02a75110cd469a607ed2df1b98a65b45b23bfd79291c36095f` | `80838bf8d1b10c56c64a402afab2a74b04cede3416ccd6638be1aa7f77f5e469` |

## Files released under another name

| Name in the study | Name here | Why |
| --- | --- | --- |
| `report-pdf/manuscript.pdf` | `report.pdf` | run output kept among the results, renamed so that no file ends in .log. The content is unchanged |
| `results/recheck/run.log` | `results/recheck/run_output.txt` | run output kept among the results, renamed so that no file ends in .log. The content is unchanged |
| `results/reproduction-laptop/run.log` | `results/reproduction-laptop/run_output.txt` | run output kept among the results, renamed so that no file ends in .log. The content is unchanged |

## Generated for the release

- `REPORT.md` is written by `code/make_report_v2.py` from the released template and outputs. It differs from the study's own report only on lines 5, 17, 18, 132, 220, 224, 226, 227, which carry the wording changes of `REPORT.template.md` listed above. Every number is the same.
- `requirements-lock.txt` lists the full environment of the study's laptop runs.
- `README.md`, `LICENSE`, `CITATION.cff`, `HISTORY.md`, `.gitignore`, `data/README.md` and the three scripts in `code/tools/` were written for the release.

## Left out of the release

- **`STATUS.md`.** Internal working status of the study. `HISTORY.md` gives the dated sequence, and `DECISIONS.md` is released.
- **`REPORT.md`.** Regenerated in the release from the released template and outputs by `code/make_report_v2.py`.
- **`logs/`.** Console transcripts of the runs, with scratch paths and job identifiers of the second computer. Not pinned. The outputs they accompany are released and match `FROZEN.md`.
- **`data/raw/<source>/`.** Third-party inputs, fetched by `code/tools/fetch_inputs.py` (see `data/README.md`).
- **`.venv/, __pycache__/`.** Environment and caches. `requirements-lock.txt` gives the environment.

## Working words kept in pinned files

These files are pinned by digest, so they are released as they are. In them "the hub" is the language-model assistant that coordinated the study and "the owner" is the author. `PROTOCOL.md` also names the tool that ran jobs on the second computer.

- `AMENDMENTS.md`. owner
- `FROZEN.md`. hub, owner
- `PROTOCOL.md`. hub, owner
- `REVIEW-before-freeze.md`. hub, owner
- `code/explore_laws.py`. owner
