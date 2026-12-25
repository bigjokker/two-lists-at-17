# R230 four cases (B45136, B58580, B70006, B70301): reader and test instructions

L-Fable, 23 December 2026 UTC. Local, computer- and AI-assisted, author level, unrefereed.

* Proof: `PROOF.md` (sections 1-3 setting, uniformity rules and Lemma C; 4 the common lemma for the three
  order-four rows; 5 the accident B70301; 6 dependencies; 7 comparison with the older decisions).
* Report: `REPORT_FOR_ASTRA.md`. Decisions (machine-readable): `out/DECISIONS.json`.
* Data: `out/JETS_D4.json` (exact slice jets, gr spaces, classes and exact bins), `out/ORDER4.json` (lemma
  hypotheses and controls), `out/B70301.json` (default route), `out/variants/` (load-bearing variants, minimal
  route), `out/SUBSETS.json` (which generators carry gr_2, gr_3), `out/COMPARE.json` (older records, literal rows).
* Inputs: only `bot_work/after228/base/REPS.bin` (`SOURCE_BINDINGS.json`). Freeze: `FREEZE.json`,
  `FREEZE_ADDENDUM.json`. Runs: `RUNS.md`, receipts in `logs/`.

## Clean test

Requirements: Python 3.11 with numpy (no python-flint, no Sage). From the work7 root:

    python -I -B fable/r230/four_cases/code/lf_verify.py

On the shared PC run it under the guard (1 core, 2,000 MiB, about 140 s, peak about 1.2 GB):

    python -I -B bot_work/round83/run83.py native --owner <you> --tag <fresh tag> --cores 1 --mem-mib 2000 --wall-s 1200 --logs <your logs> -- fable/r230/four_cases/code/lf_verify.py

A copy of this folder runs anywhere: `python -I -B <copy>/code/lf_verify.py --reps <path>/REPS.bin`.

The program checks the binding, regenerates every output and compares it with the frozen file (timing keys
removed), rebuilds `DECISIONS.json`, and runs six negative controls that must fail closed (changed record byte,
swapped record, tampered single-orbit flag on a merged class, coarser binning, missing second-level successor,
missing stratum). It writes `replay/verify_<UTC>/VERIFY_SUMMARY.json` and exits 0 only if everything passes.

Individual programs (same flags as in RUNS.md): `lf_jets.py --rows 45136,58580,70006,70301 --D 4 --out ...`,
`lf_order4.py --jets out/JETS_D4.json --out ...`, `lf_b70301.py --jets out/JETS_D4.json --out ... [--no-pi56]
[--no-lemmaV] [--no-gr4]`, `lf_subsets.py --jets ... --out ...`. All programs are single-process and windowless
(each output records `console_window_zero`).
