# Slim checker for the square B37041: from Lemma S to the leaves

Opus for bigjokker · R233 · 24 December 2026 (UTC). Local, computer- and AI-assisted. This is an independent
implementation by a second author, not an external or human review.

## Command

From any directory, with Python 3.11, numpy 2.2 and python-flint 0.9.0 (no sympy), assertions on:

```text
python -I -B op233_check.py REPS.bin M7_EXPECTED_DIR OUT_DIR
```

Inside the R232 reader package, with this folder copied to `M7_square/opus_checker_R233/`, that is
`python -I -B M7_square/opus_checker_R233/op233_check.py data/REPS.bin M7_square/expected NEW_OUT_DIR`.
OUT_DIR must not exist. The checker writes only inside OUT_DIR. The exit code is 0, and the last line starts with
`PASS`, only if every step passes and all five corrupted copies of the producer's records are rejected.

**Cost** (run op233_chk01, run83 native, one core): 62 s wall, peak commit 577 MiB.

## Inputs (explicit; nothing is read from any other place)

| Input | What | sha256 in the R232 reader |
|---|---|---|
| REPS.bin | the 70,330 residue rows (data/REPS.bin) | d67ca9843892cab2c43ec70ed5bc40f13c42dfa6f2d5959addea8cea3166af01 (only the row B37041 is used) |
| M7_EXPECTED_DIR | the producer's records: FINER4.json, FINER4_noV2.json, CONE2_r2.json, STAB.json, RECT2_DF4.json (M7_square/expected) | must equal JOBS.json `expected_sha256`; checked when ../JOBS.json is present |

The checker's own files are listed with their sha256 in `op233_check.py` (FILES_SHA), and every one is asserted at
start-up.

## What it checks

1. **Binding.** The record B37041 equals the reduction of the chart centre: the exact projector of
   W = ⟨(0,0,1,0,0,−1), (0,0,0,1,−1,0)⟩. Its vertex stabiliser (order 16) equals the chart group.
2. **Regeneration of the inputs of the chain**, with my R232 code (lib/op_sq_own.py):
   * the global list ring (exact ranks over Q and mod 17, certified forms of degrees 2, 4, 6);
   * the census of the 1,914 direction classes with stabiliser;
   * Lemma S (forms + Lemma V) at all of them, giving 1,903 passes and 11 failures.

   Both outputs must equal the shipped data/RING_OWN.json and data/STAB_OWN.json, apart from timing fields.
3. **The eleven classes** (op233_square.py, my frozen R233 program, unchanged):
   * all-words witnesses of the finer algebra W(a): every word of weight ≤ 4, exact ranks over Q and mod 17 at
     cutoffs 1–4, certification by saturation;
   * Lemma S with four function pools;
   * the second level wherever pool (iv) fails: Reynolds split, slice, leading forms with the rules H2/H3;
   * complete enumeration of T′(F₁₇): C1 with zero, the free Jacobian, Lemma S at each stabiliser orbit, and the
     third level where that fails.

   Its canonical output must equal the frozen one (sha256 eb3b320d..., timing fields removed).
4. **The producer's records against the regeneration** (compare_square.py; 250 keyed checks, every list in both
   inclusions):
   * the eleven = STAB failures, with H, Lemma S ranks, cotangent dimensions and the histogram's failure cells;
   * FINER4 (V'' refined) and FINER4_noV2 at all eleven: sub-class sizes, generators, word count (the complete
     enumeration of multisets of length 1–4), ranks by cutoff, certified degree, gr_finer, Lemma S with and without
     the finer forms, and the pass flags;
   * the W(a) passes and the classes left; the second-level passes;
   * CONE2_r2 at the five classes: aH, mH, gr₂/dimA₂, gr₃/dimA₃, forms used, points, collisions, free and deficient
     points, and the stabiliser children as literal sets of η. Each child's (K, rank, cotangent, verdict) is checked,
     with H-orbit keys of ξ = Vb·η, the third-level invocations and the third-level data;
   * what is left = SHORT_SWAP, THREE_FIXED and the rectangle;
   * the rectangle's second-level ring 6/7, 4/4, 24/26.
5. **Negative tests.** The same comparison on five corrupted copies of the producer's records. Each must be rejected:
   * (a) one word deleted from the all-words witness at (15,15,1,16,1,0) (word count 12,649 → 12,648);
   * (b) one third-level re-entry deleted at (16,1,0,0,0,0) (child [0,0,16,1,0], count 296 → 295);
   * (c) one nonrectangle child moved (η [1,0,0,0,0] → [2,0,0,0,0] at (16,1,0,0,0,0));
   * (d) a cubic form claimed where H2 is not complete (gamma3 and forms_used[3] 0 → 1 at (15,2,0,16,1,0));
   * (e) the certified degree lowered (4 → 3 at (15,15,1,16,1,0)).

## What it is, and what it is not

* It **regenerates** every number it compares, from the definitions (CHUNK1 §§1–3, LEMMAS_R232 §§1–4), with code
  written by Opus. It imports none of the producer's modules (sq_*.py) and does not run them.
* It shares with the producer the method and the chart (BW, BN; t row-major; the group in permutation order). The
  T′ basis is the canonical rref basis of the column space of I − E_H on both sides.
* It does **not** check:
  * C1 at the centre (Astra's verify.py, damage.py; the lead's both_orders.py);
  * the free directions (FREE, FREE_V2; recomputed independently in R232, opus/r232/recursion);
  * Lemma M\* and the eight rectangle comparisons (RECTANGLE §§1–4, tie_check.py);
  * the hand notes SHORT_SWAP and THREE_FIXED (hand_checks.py).

## Load-bearing parts (from the R233 variants run, not checked here)

* W(a) at degree 4 is load-bearing only at (15,15,1,16,1,0).
* At (11,2,1,0,0,0) and (13,4,1,0,0,0) finer forms of degree 2 already suffice (cutoff-1 saturation, the V2 exit).
* At the five second-level classes the global forms with Lemma V suffice: the same gr, children and verdicts.

## Provenance

| File | Origin |
|---|---|
| op233_check.py | new, R233 (this folder) |
| op233_square.py | opus/r233/square/code/op233_square.py, frozen before comparison (FREEZE_OWN.json) |
| compare_square.py | opus/r233/square/code/compare_square.py, written after the freeze; its run op233_cmp02 gave 250/0 |
| lib/op_series.py, lib/op_f17.py, lib/lemma_m_exact.py, lib/op_sq_own.py | byte copies of opus/r232/recursion/code (sealed, DONE.json b7f879d4...) |
| data/RING_OWN.json, data/STAB_OWN.json | byte copies of opus/r232/recursion/out (sealed, same seal) |
