# PATCHES: lab paths in the shipped copies

## In plain words
A few lab files name lab folders: the instrument of the evidence bar imports its kernel from an absolute lab folder and names the lab's memory-cap launcher in its usage line, two result files record the instrument's lab path, and the three independent-seat reports name their own lab folders. Each shipped copy has those folder names replaced by placeholders from one fixed table, `tools/path_patch.json`, applied in the order below. The substitution is exactly reversible: `tools/check_pins.py` restores each patched file in memory and checks that the restored bytes have the lab sha256 (`tools/pins.json`, which equals the hashes printed in the paper, Part III). Nothing was redacted in this release.

One placeholder is functional: in `uni/build2/certify_pull.py` the kernel folder `CERT_DIR` becomes the relative path `../../cert`, which points at the shipped `cert/` when the instrument runs from `uni/unif0/` (the documented command). A run with this copy therefore records the patched file's sha256, not the sealed one; to rerun with the sealed bytes, restore the file first (`python tools/pathpatch.py restore uni/build2`) and put `cert/` on the Python path (REPRODUCE.md).

## Substitution table (applied in this order; restored in reverse order)

| Entry | Placeholder | What the original names |
|---|---|---|
| R1 | `../../cert` | lab folder of the certified kernel; the placeholder is the relative path from uni/unif0/, where the documented command runs (19 characters) |
| R2 | `<MEMCAP>` | the lab's memory-cap launcher (38 characters) |
| R3 | `<LAB>` | lab project folder of this lane (18 characters) |
| R4 | `<LAB-JSON>` | the same lab project folder, as written inside JSON strings (escaped backslashes) (21 characters) |

## Patched files

| File | Pinned | Original sha256 | Patched sha256 | Entries (count) |
|---|---|---|---|---|
| uni/build2/certify_pull.py | yes | `ecb3dcc936100e7a8c216968b33f6ff0ec268b409156db6c4ad1bed5b1ac6e2a` | `cb8d22d3340cfc4cbf0addafc17248b8cd95644a99208cd92e5a20e5bbe20916` | R1: 2, R2: 1 |
| uni/seatB_allk/REPORT.md | yes | `f4ff42db5bf0817b6d3dfb8f118ce2fd398f292e263c599043a0935b4a28ff7c` | `869a3beb12b44c43950c2e8c4e297ccfd9a3bcdc65d89750d43121e709670e69` | R3: 3 |
| uni/seatB_cc/REPORT.md | yes | `6b04d43e59fe69a7b72050f9428494d99b36b1119812f961e1623c2c4c02f999` | `2a9e1fa50f0e61940d9d11e909aff5a650a05ec52aa8a902046ef6e307c8a8b0` | R3: 2 |
| uni/seatB_unif0/REPORT.md | yes | `810d4800a3709ee6ee2f02e6fb5089228352d14e7ebd0c2c6ce2900631e6d6a3` | `75ce718fb342f5db645e502720fdc5771ce74667cdbaf6062c90815021e67ff7` | R3: 2 |
| uni/unif0/results_unif0.json | yes | `9f93c1fd2f9925ecd12ae6ba7378aa6d8c935f44d6a15f9d6471945f90e75071` | `8eaec74364e81da0654bf46afabe728d62d05ffc19ca4a3316228f6a60e29a64` | R4: 1 |
| uni/unif0/results_unif0_plant.json | yes | `3209b3a182c197f71ee95d1f85da0af8ab0a4bf03f1377a6dace268b08a33aca` | `f273861dba9fd86a1efe0ea721fb5e3b30631d2f6cccb67bf443c184ccf219d2` | R4: 11 |
