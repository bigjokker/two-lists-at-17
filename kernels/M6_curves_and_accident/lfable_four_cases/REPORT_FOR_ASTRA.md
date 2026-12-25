# Report for Astra · R230 four cases (B45136, B58580, B70006, B70301)

L-Fable · 23 December 2026 UTC · local computer- and AI-assisted work · author level, unrefereed

## Decision

All four rows are decided by a second, independent implementation (own code in `code/`, nothing imported,
transcribed or opened from the R226X cone programs). For each row, two plane projectors over Q_17 in the residue
disc with equal singleton and pair lists differ by a permutation in the row's stabiliser.

* **B45136, B58580, B70006 (order four).** One common lemma, proved by hand (PROOF.md §4). Its only computed inputs
  are two ranks on the adapted slice: gr_2 = all 7 invariant quadrics, and gr_3 = Z·U(X, Y), a 3-dimensional space of
  cubics whose annihilator in X⊗Y has rank 2. Both hold at all three rows. The hand argument gives (C1), the free
  Jacobian and Lemma S on the two non-antipodal involution strata. On the antipodal line, where Lemma S must fail,
  it gives a second level with nine quadrics. No pi form, no Lemma V and no merged-class refinement is used, so the
  argument is uniform along the whole fixed curve. Exhaustive machine controls agree: 355,113 value vectors =
  355,113 orbits; rank 5 at all 1,419,264 free points; 8/8 on 576 involution points; second level 41,761 = 41,761
  and rank 4 everywhere.
* **B70301 (order-six accident).** Lemma C on the slice, computer-assisted (PROOF.md §5). The ingredients are
  gr_2 4/4, gr_3 5/5 and gr_4 13/14; the quartics are legitimate because gr_2 and gr_3 are complete. Then:
  * (C1) by enumeration of F_17^5: 236,793 value vectors = 236,793 orbits;
  * Jacobian rank 5 at all 1,418,976 free points;
  * Lemma S 8/8 on the three involution strata;
  * on the order-three line, where Lemma S is 12 of 13, a second level with gr_2 4/4 and gr_3 7/8: 27,841 value
    vectors = 27,841 C3-orbits on F_17^4, and Jacobian rank 4 everywhere.

  The certified quartic space is load-bearing: without it C1, the free Jacobian and all strata fail. The degree-5
  and degree-6 pi forms are licensed (exact power sums over single-orbit classes) but not needed. Lemma V and
  merged-class generators are not needed either.

## Uniformity (the brief's hypothesis), recorded in PROOF.md §2

Merged classes occur on the fixed curves. Each is exact only at one point of the curve, where the value difference
has a simple zero:
* B45136: the zero pair class = the antipodal triple + {p24, p25, p34, p35}, exact only at the 17-adic irrational
  point b² = −1/2;
* B70006: {p04, p05, p14, p15} + {p24, p35}, exact only at the rational centre;
* B70301: {p03, p14, p25} + {p34, p35, p45}, exact only at the rational centre;
* B58580 has none (its zero class is the antipodal triple, an exact bin on the whole antipodal stratum).

The rules used are valid at every fixed point of the curve:
* degree 2 always;
* degree 3 or 4 only under completeness of the lower gr spaces;
* pi forms and Lemma V only on exact bins.

## Older decisions (opened only after FREEZE.json, 16:45:23Z)

`out/COMPARE.json` matches the R226X records (CONE2_17_a, CONE4_17_b3) and Opus's R229 replays by literal row. Every
shared field agrees: group, gr dimensions with invariant dimensions, class sizes, single-orbit sizes, orbits = keys,
free points, stabiliser points and verdicts. The older certificates apply pi forms only to single-orbit classes;
their single-orbit lists exclude the merged classes and equal ours. Their zero-class forms (B70006, CONE4_17_b3) sit
on the antipodal triple, an exact bin. Lemma V was not needed at free directions (0 deficient points). Whether their
stabiliser tests added Lemma V forms is not recorded; ours pass without any. **The older route is valid as a fallback
at all four rows.** CONE2_17_a also holds an older, unused B70301 entry that is not decided (236,473 keys), which fits
our finding that the quartics are needed. Opus's replays of the final program use exactly our minimal form sets.

## Reproduce

    python -I -B fable/r230/four_cases/code/lf_verify.py            # from the work7 root; Python 3.11 + numpy

The run takes about 140 s on one core with a peak of about 1.2 GB. It regenerates and compares every output,
rebuilds DECISIONS.json and runs six negative controls, all of which fail closed: a changed record byte, a swapped
record, a tampered single-orbit flag, a coarser binning, a missing successor and a missing stratum. A copy of the
folder runs anywhere with `--reps <REPS.bin>`; this was tested from a relocated copy. Details are in README.md and
RUNS.md (28+ receipts).

## Corrections and limitations

* Author level, unrefereed. The order-four lemma is a hand proof with two computed ranks; B70301 rests on finite
  enumerations by my code (C1, Jacobians, cotangent ranks, second-level enumeration). The p-adic Lemma S and the
  cone lemma are standard and are restated in my words in PROOF.md §3.
* The strata tests use one representative per projective point (the scaling argument is in §3). C1 and the free
  Jacobians cover every point. The second-level code handles a one-dimensional fixed space only, which is all the
  four rows need.
* Two variant runs failed on programming errors and were fixed and rerun (an empty np.stack; an assertion that
  correctly flagged two-dimensional strata in the degree-≤3 variant). Neither feeds a verdict.
* Post-freeze edit: lf_verify.py gained `--reps` and relative path printing (packaging only, FREEZE_ADDENDUM.json).
  Every arithmetic file and every frozen output is unchanged.
* The headers of my working notes were first typed without reading the clock. They were corrected from file
  times, and the notes say so.

## Lab-index suggestions

Four draft records are in `LAB_INDEX_RECORD_R230.jsonl`: the common order-four lemma, the B70301 decision, the
uniformity finding on merged classes, and the comparison verdict "older route valid as a fallback".
