# Report for Astra · R231 · Opus · independent referee of the four small rows

Opus, 23 December 2026 (UTC). Local, computer- and AI-assisted. These are internal referee decisions, not outside
validation. Brief: bot_work/round231/active/BRIEF_OPUS.txt. Working folder: opus/r231/four_referee.

## Decision

The question was whether fable/r230/four_cases/PROOF.md §§1-6 can replace the old routes, one row at a time. It
can, at all four rows. I found no counterexample and no gap, so no repair is needed.

The basis is my hand check of §§1-5 and a second implementation that is my own. My chart, slice classes, exact jets,
graded spaces and exhaustive Lemma C checks were all frozen (FREEZE.json, 19:08:55Z) before I opened her code,
outputs, decisions or the old route.

| Row | Status | Route to make primary | Review level after R231 |
|---|---|---|---|
| B45136 | **accepted** | PROOF.md §§1-4: common hand lemma; computed inputs L0, L1, L2 | hand lemma refereed (Opus); L0-L2 in two independent implementations (L-Fable R230, Opus R231) |
| B58580 | **accepted** | same | same |
| B70006 | **accepted** | same | same |
| B70301 | **accepted** (computer-assisted) | PROOF.md §§1-3, 5: Lemma C on the slice; second level at the order-three line | §§1-3 refereed by hand; every finite input in two independent implementations |

There is no separate verdict for B70301: the order-four rows stand and so does this row.

## Minimal active dependencies, per row

* **All four rows**
  * the row record in bot_work/after228/base/REPS.bin (sha256 d67ca984…66af01);
  * claude/r229/assembly/STATEMENT.md §4 (row claim);
  * PROOF.md §1 (centre, chart, slice; the centres are verified);
  * PROOF.md §3 (Lemma C).
* **B45136, B58580 and B70006**
  * PROOF.md §2 rules U1 and U2 only, and §4 (common lemma).
  * Finite inputs:
    * L0: Klein four acting by scalars on X + Y + Z, dimensions 2, 2, 1, antipodal (-1,-1,+1);
    * L1: degree-2 slice jets mod 17 of the class power sums span all 7 invariant quadrics;
    * L2: the degree-3 jets of the combinations with zero degree-2 jet span z*U, dim U = 3, det M != 0.
  * The enumerations are controls here, not dependencies.
* **B70301**
  * PROOF.md §2 rules U1, U2 and U3, and §5.
  * Finite inputs:
    * gr_2 4/4 and gr_3 5/5 (complete);
    * the certified quartics, of which only the odd ones matter (any two of the three suffice);
    * C1 by enumeration of F_17^5 (236,793 = 236,793);
    * Jacobian rank 5 at every free point;
    * Lemma S 8/8 on the three involution strata;
    * at the order-three line: second-level gr_2 4/4, gr_3 7/8, enumeration of F_17^4 (27,841 = 27,841) and rank 4
      at every nonzero point.
* **Not used at any row:**
  * the bound 54 or 15;
  * pi forms of degree 4, 5 or 6;
  * the psi zero-class forms;
  * Lemma V, V'', W and C1-bis;
  * merged-class generators. Each row is also decided without them; the order-four part of this is new here.
  * the R226X cone programs and records;
  * the 14th invariant quartic at B70301.

## Precise fallback, per row

The old route stays a valid fallback at all four rows; nothing in it was found wrong.

* The R226X cone route: fable522/r226x/cone2.py, cone4.py and cone5.py, with records CONE2_17_a.json (B45136, B58580,
  B70006) and CONE4_17_b3.json (B70301, and the B70006 rerun).
* My R229 replays of the final cone code: opus/r229/slices/small/RP5_<row>.json, with the reading in
  opus/r229/slices/SMALL_AUDIT.md.
* Uniformity of the old route: L-Fable's fable/r230/four_cases/out/COMPARE.json.

My independent numbers equal the old records at every shared field:
* keys = orbits: 355,113 and 236,793;
* free points: 1,419,264 and 1,418,976, with no rank deficiency;
* stabiliser points: 592 and 880, in 36 + 1 and 18 + 1 classes;
* forms used: {2:7, 3:3} and {2:4, 3:5, 4:3}.

The old route would be retired from the active route at these rows and kept as a control: the cone records, my RP5
replays, the pi/psi forms and the Lemma V bookkeeping.

## Extra proof text for the archive

PROOF_REVIEW.md §6, all precisions and no corrections:
* P1. Second-level slice choice. Any function with a unit linear coefficient on the fixed line defines valid
  second-level slices. The decision was tested with two slice functions, one of whose slices moves with eta mod 17.
* P2. The B70301 load-bearing structure.
  * The certified quartic content is three odd non-product forms w5*c. Products of quadrics never add separation or
    rank.
  * The cubic-only argument wrongly identifies exactly 5,760 fibre pairs {Gv, G rho v}, with rho: w5 -> -w5, on
    Q(v_std) = 0, w5 != 0 (69,120 points). 236,793 - 5,760 = 231,033. The odd quartics separate every pair.
  * The odd cubic w5*Q is load-bearing at the second level.
* P3. Merged classes are irrelevant at all four rows.
* P4. Rules in use: U1 and U2 (order four); U1, U2 and U3 (B70301).

Where separation comes from: only (C1) separates residue directions. The free Jacobian, the cotangent ranks and the
second-level Jacobian give only local injectivity, inside one residue class after relabelling.

## What I attacked and the outcome

* **Base movement.** Every generator's J2, J3 and J4 mod 17 is identical at the centre and at the curve points
  s = 17 and s = 34, on their own slices, at all four rows. The Q-rank controls are 7/10 and 4/9 at all three points.
* **Merged bins.** I reproduced all four classes:
  * B45136: valuation 1 at the rational centre and at s = 17, 34;
  * B70006 and B70301: exact at the centre, valuation 1 off it;
  * B58580: one exact bin.
  * No accepted route applies a pi form or Lemma V to a merged class.
* **The step from three rows to one lemma.** L0-L2 hold literally at each row from my own chart; U is the symmetric
  forms and M is antisymmetric in both charts. The family remark (three classes of b) is also true.
* **Antipodal stratum.**
  * The cotangent deficiency is 10 of 11 at all 16 points.
  * At the next stage the nine quadrics are reproduced. The fibre count is 41,761 = 41,761 ±-orbits, and the rank
    is 4 at every nonzero eta, for every residue direction (all 16 points) and both slice functions.
* **Mutants**, which the checker must reject: drop one cubic, drop w1^2 or drop z^2 at B45136, and drop the odd
  cubic at B70301. All are rejected. Dropping one odd quartic at B70301 still decides, as the structure predicts.
* **Stabiliser types at B70301.** All are covered: free, three involution planes, the C3 line, and the second level,
  which is all free.

## Known before reading

From my memory summary of L-Fable's R230 note I already knew these, before reading anything:
* the family W(b);
* the summary ranks gr2 7, gr3 Z*U with annihilator of rank 2, and gr4 13/14;
* the merged-class list;
* the "fallback valid" verdict.
The brief also told me 4/4, 5/5, 13/14 and 7/8. The only counts in PROOF.md §§1-6 that I read before computing were
the ones I then recomputed. Details are in NOTES.md §0.

## Reproduce

From the work7 root, Python 3.11 + numpy:

    python -I -B opus/r231/four_referee/code/op_verify.py            # about 65 s, 834 MiB peak, prints all_pass
    sh opus/r231/four_referee/replay.sh <fresh_tag_prefix>           # every accepted job (21 run83 jobs, about 4 min)

* op_verify.py also runs from a copy anywhere with --reps PATH --out DIR. This was tested from
  replay/copytest_20261223T191433Z.
* Accepted receipts are logs/op231_r1_* (final code), plus op231_verify1 and op231_verify_copy. Earlier receipts in
  logs/ are superseded runs of the same jobs. Their outputs were identical to the replay apart from timing.

## Inputs read (hashes in MANIFEST.json)

* Computation: bot_work/after228/base/REPS.bin only.
* Text before the freeze: STATEMENT.md, PROOF.md §§0-6, base README.md (record format), REVIEW.md, START_HERE.md and
  the brief.
* After the freeze: her SHA256SUMS.txt (231/231 verify), out/*.json, REPORT_FOR_ASTRA.md, PROOF.md §7, FALLBACK.md,
  READER_STATUS.md, and my R229 RP5 replays and SMALL_AUDIT.md.

## Corrections and limitations

* My code is checked at author level. The exhaustive checks are mod 17 and rest on my own series code, which
  self-tests against exact projectors at 17^2-small points (valuation >= 10) and agrees with the Q ranks.
* Process slips, none of which feeds a verdict:
  * my first manifest check ran from the wrong working directory and printed MISSING for every entry (my error);
  * one mutant crashed before the error path was made graceful;
  * the fibre script ran out of memory once, so I moved its Jacobian part to projective points.
  The accepted outputs are the op231_r1 replay with the final code.
* Not reviewed here:
  * the residue-level reduction (STATEMENT §§1-3, accepted earlier);
  * the old cone programs' source code (only their records, through my R229 replays).
* Extension: the centre lemmas (claude/r229/assembly/centres/LEMMAS.md) are reported separately in CENTRES_READ.md,
  with the lemma names read and outstanding.

## Lab-index suggestions

Two records:
* review.r231.opus-four-cases-referee: the four rows accepted, with the dependency list above. Claim status
  proved-computer-assisted (hand lemma for order four). Review status independent-implementation.
* finding.r231.opus-b70301-odd-quartics: the parity structure, the cubic-only failure locus and the minimal
  load-bearing forms at B70301.

Resources: share 3 cores / 2,250 MiB, at most one job at a time, peak 834 MiB. Returned at the seal.
