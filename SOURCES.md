# Where the parts of this edition come from

## Retained modules (`kernels/`)

The nine module folders `M1_census` ... `M9_lemma_m_star` under `kernels/` and `data/REPS.bin` are byte-identical copies of the corresponding folders of an
earlier internal edition of this work by the same author (archive dated 24 December 2026, SHA-256
9e99d3d38ade2ce7e2141785e4c52f96f2bd0af7381540c917a0ac9e364ed565). Nothing inside them was edited, renamed or normalized:
their programs read and write the paths they always did, and their outputs are compared with `data/expected` by the run
wrapper. A module's *manifest digest* below is the SHA-256 of the lines `<sha256>  <path>` of its files, sorted by path,
each line ending in a newline; `SHA256SUMS` lists every file.

| Folder | Edition name | Files | Manifest digest | Role |
|---|---|---:|---|---|
| `M1_census` | census | 6 | `3d756ebd5330db58...` | residue equations, stabilizers, distinct orbits, masses, keys, the three collisions (old linear-system proof, kept as a control) |
| `M2_common` | common | 1 (archive) | `9f01b82d3fd0bb39...` | the 70,096 common rows: linear rank test, invariant algebra, short tests |
| `M3_rank_one` | rank_one | 14 | `222131d57d16de90...` | hand proofs and finite checks for the 216 rank-one rows with nontrivial stabilizer |
| `M4_cross_certificates` | cross_certificates | 18 | `b376a436da3ea4b3...` | the 352 explicit W(b) certificates at the cross |
| `M5_s3_hexagon` | s3_hexagon | 1 (archive) | `29c7db9bbcae0705...` | T12, T14 and the hexagon |
| `M6_curves_and_accident` | rectangles, small_rows, small_rows_check | 53 | `2c2e20635be4ab26...` | the six rectangles; the four small rows (primary route and an independent implementation) |
| `M7_square` | square, square_check | 35 | `0384ed06ebe21130...` | the square: both levels, the third-level descents, an independent checker |
| `M8_centres` | centres | 52 | `ed3eb27cc156de91...` | the four centres: every step of each chain |
| `M9_lemma_m_star` | lemma_mstar | 4 | `56b72c5c91354823...` | exact checks of Lemma M* at the two rectangle directions |
| `data/REPS.bin` | data | 1 | `0391b8593b7b968a...` | the 70,330 residue rows |

The folder and file names inside `kernels/` are historical: some contain internal draft labels (a round number in an
archive name, a reviewer's name in a folder name). The same labels appear in the step keys of `run/plan.json` (they are
the keys of the earlier edition's run plan) and in the module outputs stored under `data/expected/`. They are kept because the programs refer to them; the second column above connects the names in the appendices to their folders. Some working documents inside the modules cite folders of the
author's private workspace that are not part of this package; nothing in this package depends on them, and the paper
replaces those documents as the account of the proof.

## New in this edition

- `kernels/Q_quick/`: the quick route (standard library): `tiny_census.py` (the census of `data/REPS.bin` with the three
  masses and the keys in a few lines), `tiny_check.py` (the three exclusions modulo 289 from the witnesses in
  `witnesses.json`, with one worked row), `tiny_census_controls.py` (three damaged copies must be rejected). Plan steps
  `Q.census`, `Q.collisions`, `Q.census.controls`. Written for this edition independently of the retained modules.
- `kernels/T1_charts/`: the chart-binding check (`charts.py`, standard library): for each of the twenty charts that the
  modules use for the eighteen exceptional rows, the centre projector is 17-integral and reduces to the stored row under
  the stated vertex map, the chart covers the residue disc, and the stabilizer of the row fixes the centre exactly. The
  module for T12, T14 and the hexagon never reads the row file; this check supplies the binding. Run as plan steps
  `T1.charts` and `T1.charts.controls`.
- `paper/`: the manuscript and its appendices.
- `data/rows.tsv.gz`: the row-to-proof index, built from the bytes of `data/REPS.bin`, the route table of the earlier
  edition and an independent recomputation of every stabilizer.
- `data/expected/` and `run/` contain the comparison files, execution plan, launcher and normalization rules. The
  retained jobs use rerun results checked against the earlier computation. The new checks have their own reference
  outputs. File integrity and row references can be checked separately from regeneration.
- `reader/` checks integrity, follows the row index, looks up one row and supplies exact examples from the final appendix.
- `README.md`, `VERIFY.md`, `SOURCES.md`, `LICENSE.md`, `CITATION.cff`, `SHA256SUMS`.

## Review

The paper describes the internal readings and the limits of independent recomputation. There is no human referee report.
