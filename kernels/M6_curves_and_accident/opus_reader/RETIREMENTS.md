# Retirements from the older route at the six rectangle rows

Opus R230 · 23 December 2026 · local, computer- and AI-assisted referee work.

**Scope.** This applies only if Astra accepts bot_work/after229/rectangle/README.md as the route for these six rows. The
old route comes from claude/r229/lead/DEPENDENCIES.md (route table) and opus/r229/slices/SMALL_AUDIT.md (sections 2-3).
Its components stay as controls. Retiring them here means only that the theorem no longer depends on them at these rows.

**What the new route uses at every row.**
- README sections 1-5 by hand.
- The finite inputs, now in two implementations: Astra's check.py (reductions mod 17) and my
  observables.py/directions.py/reader.py. My code adds the exact identities over Q(T), for every lift.
- The unchanged global steps of DEPENDENCIES.md: clearing power, residue rows, keys and relabelling.

**What it does not use.** No curve bound, no sextic or psi forms, no Lemma C enumeration of slice points, no
Lemma M, no second chart.

| Row (T mod 17) | Old deciding route | Old dependencies the new route bypasses | Status change if accepted |
|---|---|---|---|
| B58924 (1) | R226X cone5 r3 (CONE5_17_r3): Lemma C on the adapted slice, certified to degree 6; C1 holds, 32 rank-deficient free points in one class j(-1,-1,0,1,0) | **Bound 54**: (U) UPPER.md dim J<=4 <= 54, and (T) its transfer, L-Fable R227 SATURATION.md Lemmas A+B. They certify one psi sextic: generator 69 against a 68-dimensional product span. Also the C2 enumeration over 17^5 slice points. | Last load-bearing use of 54 in the two-list proof (DEPENDENCIES "statements used", item 1: "Load-bearing for B58924 only"). If accepted, **the bound 54 is no longer used anywhere**. |
| B70246 (6) | R226X cone5 r2 with 54. C1 fails at 8 colliding orbit pairs j(1,-1,1,1,1) vs j(-1,1,-1,1,1). | Bound 54 ((U)+(T), the same sextic). Also **Opus R229 extension** opus/r229/extension (C1-bis, Q(T) saturation by rank 7 on UPPER.md's curve, curve_bind), which is author level and unrefereed. | Both the 54 route and the author-level extension are bypassed. |
| B34385 (8) | R226X cone5 r1 with 54. C1 fails at 8 colliding orbit pairs, e.g. (6,6,15,6,2) vs (11,11,15,11,2). | Bound 54 ((U)+(T)). Also **Opus R229 extension_b34385** (same chain: probe_sat, lmap_rank_T, curve_bind), which is author level. | As for B70246. |
| B52042 (5) | R226X cone5 r4_split and r4_full (**split / full** regimes), with my R229 regime-partition proof: a direction is G-fixed iff v(y') > e_f. The full chart sits at P(T*), the exact merge point. In the README chart T* = -2/3, the root of 3T^2 - 4T - 4. R229 wrote T* = 2/3, the same point under T -> -T (factor 3T^2 + 4T - 4). | **six23** (after227/quartic/six23.py: exact Q ranks 1, 8, 19, 53, 107, 231 of the full chart through degree 6), the split/full distinction, the second (full) chart, the 17^6 C1 enumeration and the zero-class psi sextic of the split regime. The 54 bound was never used here; the TALLY_17 entry is not real (R229). | One chart for the whole disc. The merged bin is handled by README section 4.2 at every offset valuation (below, equal to and above e, and the exact merge). |
| B58141 (3) | R226X cone4 a1: Lemma C, certified to degree 4; H2 by Lemma M (gr2 6 of 7, orthogonal to q) | Lemma M at the antipodal fixed base point; the cone4 enumeration. No bound was used. | Previously a single implementation (DEPENDENCIES: "1 (+ replays)"). Now two independent routes; the new one needs no Lemma M. |
| B65438 (4) | R226X cone4 b2: as B58141 | As B58141. | As B58141. The merged bin {02,13,45} + M+ is handled by README section 4.2. |

**What is not retired.**
- The R226X runs and Opus R229 files remain valid controls. Nothing in them was found wrong.
- The other four small rows (B45136, B58580, B70006, B70301) are L-Fable's R230 assignment.
- The square, hexagon, S3, cross and centre rows have their own routes.
- The global steps of DEPENDENCIES.md are unchanged.

**One wording precision carried into the route** (DERIVATION.md section 2.4). The merged p = 3 moment starts in
exact degree 2, with coefficients divisible by 17. The exact elimination over Z_17, which the exact xv = yu identity
makes possible, is load-bearing. "Starting degree" in README section 2 means the exact degree after that elimination.
Mutation B shows that dividing the raw moment by delta^3 fails whenever the merge offset t <= e.
