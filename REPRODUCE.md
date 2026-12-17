# REPRODUCE

## In plain words
Every number in README.md and paper.md comes from a result file in `uni/`. The commands below check every shipped lab
file against its hash, rerun the two certified constant computations from their sealed specs, rescore all three sealed
bars, spot-run the evidence instrument on five sealed points, rebuild the printed tables and redraw the figures, in a
fresh folder, and compare each output with the shipped file. The full evidence run (4005 points, about an hour) is not
repeated by default; its command is below.

Requirements: Python 3.11, python-flint 0.9.0 (Arb), gmpy2, matplotlib (3.x). Run from the repository root.

| step | command | what it reproduces | expected output | time |
|---|---|---|---|---|
| 0 | `python tools/check_pins.py` | every shipped lab file against its pin (path-patched copies restored in memory), the patch table, MANIFEST.sha256 | last line `check_pins: ALL MATCH` | seconds |
| 1 | `python tools/fill_balls.py --check` | the tables in README.md and paper.md and `data/headline.json`, rebuilt from the result files with an assert per printed number | `... OK` | under a second |
| 2 | `python figures/make_figures.py` | `figures/heat_dial.svg`, `figures/true_pull.svg` | byte-identical SVGs | seconds |
| 3 | `cd uni/unif0 && python verdict_unif0.py` | the evidence bar rescored from the shipped results | `OVERALL HOLDS`; `verdict_unif0.json` as shipped | seconds |
| 4 | `cd uni/cc && python cc_run.py --full && python verdict_cc.py cc_results.json` | the weight-2 constants e_G, e_D, e_R and c, recomputed | `OVERALL HOLDS`; `cc_results.json` equal to the shipped one in canonical form | under a minute |
| 5 | `cd uni/cc_allk && python cc_allk_run.py --full && python verdict_allk.py allk_results.json` | the six cases, controls A, B, D, recomputed | `OVERALL HOLDS`; `allk_results.json` equal in canonical form | about a minute |
| 6 | `python tools/reproduce.py` | steps 0-5 in `./work`, plus the control runs (`--controls`, `--plant`), and a spot run of the evidence instrument on the five sealed plant points, once honestly and once with the sealed planted error | `MATCH` on every line, last line `ALL CHECKS PASS` | about two minutes |

Steps 3-5 write their outputs over the shipped files (only run-time keys change, but MANIFEST.sha256 will then differ); run them in a copy of the repository, as `tools/reproduce.py` does in `./work`.

`tools/reproduce.py` compares JSON outputs by canonical content (`tools/canon.py`: sorted keys, run-time keys removed;
the control runs' `timing` blocks, which hold only run times, are removed too) and SVGs byte for byte. In the spot run,
each honest result must equal the entry for the same point in the shipped `results_unif0.json` (timing keys aside), and
the planted-error run must equal the shipped `results_unif0_plant.json` (same points, same status, same error text,
none certified).

**The full evidence run** (about an hour, under 1 GB):
```
cd uni/unif0
python ../build2/certify_pull.py --points points_unif0.json --out results_unif0.json --allow_sealed
python ../build2/certify_pull.py --points points_unif0_plant.json --out results_unif0_plant.json --allow_sealed --plant_error drop_dirichlet_terms
python verdict_unif0.py
```
The shipped `certify_pull.py` imports its kernel from `../../cert` (PATCHES.md), so this runs as is, but it records the
patched file's sha256, and `verdict_unif0.py` (which checks the sealed hash) then reports `integrity False` while every
scored item can still be read. To reproduce the sealed hash as well, first restore the sealed bytes and put the kernel
on the Python path:
```
python tools/pathpatch.py restore uni/build2
cd uni/unif0
PYTHONPATH=../../cert python ../build2/certify_pull.py --points points_unif0.json --out results_unif0.json --allow_sealed
```
(The restored file names an absolute lab folder for the kernel; that folder does not exist on your machine, so Python
finds `cert_core_ec.py` through PYTHONPATH.)

`paper.pdf` is typeset from `paper.md` by `python tools/make_pdf.py --katex <dir>/node_modules/katex` (needs
markdown-it-py, PyYAML, PyMuPDF, Node.js with KaTeX 0.16 and Chrome or Edge); `paper.md` is the reference text.

Not reproduced here: the independent seats' own programs (their reports are shipped in `uni/seatB_*/REPORT.md`, and
Delta's true-pull values in `uni/seatB_allk/part3_delta.json`), and the prior-art searches.
