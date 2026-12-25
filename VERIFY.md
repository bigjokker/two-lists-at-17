# How to check this edition

Everything runs offline from the extracted folder. Use Python 3.11 with assertions enabled (`python -I -B`, never `-O`).
The reader, examples and launcher use only the standard library. For the full computation install NumPy 2.2,
python-flint 0.9.0 and SymPy 1.14 in the Python environment. All 86 steps were tested on Windows with Python 3.11.9.
Linux checks covered a subset. Set a short scratch path on Windows and keep the original bytes, including line endings.
The preprint can be read without running any programs.

## 1. File integrity and the row index (seconds, standard library)

| Command | What it does | Kind of evidence |
|---|---|---|
| `python -I -B reader/examples.py` | Rational, pentagon and heptagon pairs. Expected permutation counts are 16, 0, 0. | exact examples, standard library |
| `python -I -B reader/reader.py verify` | SHA-256 of every file against `SHA256SUMS`, no missing or unlisted file; `data/rows.tsv.gz` against `data/REPS.bin` (bytes of every row), exactly one primary decision per row, all 70,330 rows present once, every link resolves | file identity and index consistency; proves no theorem |
| `python -I -B reader/reader.py row B34387` | one row: its bytes, stratum, stabilizer order, route, module, the paper section that proves the route, the plan jobs that check its finite input and the record that holds its decision | lookup after integrity check |

A clean verification ends with `RESULT verify: PASS`. File integrity has its own INTEGRITY_OK or INTEGRITY_FAIL line.
Only Git administration at the root is ignored. The reader checks each row against the census and follows its
reference into the appropriate table, shape, chart or program decision. For M5 the shared verdict is linked
via the three individual chart records. The index and execution plan also have edition-specific digests in
`reader/bindings.py`. A checksum detects changed bytes. Authenticate a download separately against the release.

## 2. Running the module checks

`run/full.py` copies `kernels/` and `data/REPS.bin` into a scratch folder `OUT/X` (`OUT` must not exist and must lie outside
the package), checks the copy against `SHA256SUMS`, runs the selected steps of `run/plan.json` there in dependency order,
and compares every declared output and the last line of each program's standard output with `data/expected` after the
rules in `run/normalize.py`. A selection includes its dependencies. The summary names its scope and reports PASS, FAIL
or INCOMPLETE. Exit codes are 0 on success, 1 on failure, 2 on usage or initial integrity errors and 3 for an
incomplete run. Use `--jobs N` for up to N simultaneous child processes. The serial default trades speed for memory.

The comparison normalizes scratch paths, dates in generated directory names, JSON formatting, timing and
console metadata. It ignores the listed self-digest of a timed output. It checks the square checker's printed
digest against the actual raw CHECK.json before comparing that file without its timings. M5's verdict digest
is compared literally. For five steps the comparison also includes the complete nonblank standard output.
See `OUT/RUN_RECORD.json`, `OUT/logs` and `OUT/X` for results, logs and raw outputs.

```sh
python -I -B run/full.py "../plane17 quick" --only "Q.*" "T1.*"
python -I -B run/full.py "../plane17 out" --only "M9.*"
python -I -B run/full.py "../plane17 out 2" --only M1.run_m1.all_rows M2.replay --jobs 2
python -I -B run/full.py "../plane17 full" --jobs 4
```

| Selection | Steps | Time measured (Windows 11, one core per job) | Peak memory per job |
|---|---|---|---|
| `Q.*`, `T1.*` (the quick route) | 5 | about 10 s in all | under 100 MB |
| `M9.*` | 2 | about 12 s | about 20 MB |
| `M1.run_m1.all_rows`, `M2.replay` | 2 + 1 unpacking step | about 35 s each | about 600 MB (M1) |
| everything | 86 steps including 76 module jobs, 5 quick checks, 4 extractions and a copy | about 8,700 job-seconds in all; with `--jobs 4` roughly 40 minutes | about 1.8 GB (M8) |

A step whose dependency did not pass is reported INCOMPLETE, never PASS. On Windows every module program runs as a plain
`python -I -B` child process without a console (no window opens). On other platforms `run/run_kernel.py` first installs a
stand-in for one Windows-only call that the programs use to record a console handle (it decides nothing), and then runs the
program unchanged. Use the same dependencies for a full Linux run.

## 3. What the checks prove and what they do not

- **Recomputed by the programs:** the residue equations, stabilizers, distinct orbits, masses and keys of all rows; the rank
  tests and invariant-algebra tests of the common rows; the finite inputs of the rank-one lemmas; the certificates, cone
  records and third-level comparisons of the eighteen exceptional rows; the exact checks of Lemma M* at the two rectangle
  directions; the binding of every module chart to its stored row.
- **Not checked by a program:** the hand proofs (the paper and its appendices); the passage from each finite output to the
  row claim is a written argument, indexed row by row in `data/rows.tsv.gz` and claim by claim in Appendix A of the paper.

## 4. Expected outputs and negative controls

Each of the 81 program steps has reference output in `data/expected/<step>/`. Setup steps prepare inputs.
Full success means **86 PASS, 0 FAIL, 0 INCOMPLETE**, with 201 output comparisons. To check refusal behaviour,
make one change at a time in disposable copies. Run each command with `python -I -B` and the paths above.

| Damage | Command | Expected |
|---|---|---|
| one changed byte in any file | `reader.py verify` | `INTEGRITY_FAIL`, exit 2 |
| an extra file, or a missing file | `reader.py verify` | `INTEGRITY_FAIL`, exit 2 |
| a row deleted from `data/rows.tsv.gz` (with `SHA256SUMS` updated to match) | `reader.py verify` | `FAIL every row once, in order`, exit 1 |
| edited row pointer with renewed checksums | `reader.py verify` | `FAIL decision records resolve`, exit 1 |
| an expected output changed (with `SHA256SUMS` updated) | `full.py OUT --only` that step | `FAIL` for the step, exit 1 |
| `OUT` inside the package | `full.py` | usage error, exit 2 |
| Python run with `-O` | `reader.py`, `full.py` | refused, exit 1 |

## 5. Building the paper

The 15 TeX files belong together. Copy them to an empty directory and run `tectonic plane17.tex` there with the
TeX resources available. The supplied PDF was built using Tectonic with `SOURCE_DATE_EPOCH=1798156800`.
Keep build byproducts out of the checked tree.
