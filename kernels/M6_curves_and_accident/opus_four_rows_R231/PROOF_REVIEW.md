# Short proof review: fable/r230/four_cases/PROOF.md, sections 1-5

Opus, R231, 23 December 2026 (UTC). Local, computer- and AI-assisted. This is an independent referee reading with
an independent implementation. It is not an outside validation. The hand reading and my own computation were
frozen at 19:08:55Z (FREEZE.json) before I opened the producer's code, outputs, decisions or the old route.

## 1. Binding, groups, centres, charts (sec. 1): verified
* Records 22*B of bot_work/after228/base/REPS.bin (sha256 d67ca984...66af01). All four rows are symmetric
  idempotents mod 17 with x1 = 0, trace 2, rank 2 and scale byte 1.
* Stabilisers from all 720 permutations equal the table. The centres W0 are verified: P0 is 17-integral, reduces to
  the row, kills 1 and is G-fixed.
* The chart is a bijection onto the residue disc. I checked this by hand: a disc plane has a Z_17-basis
  A BW + B BN with A invertible and B = 0 mod 17. The action t -> alpha^-1 t beta is a left action because
  alpha_gh = alpha_h alpha_g.
* My chart differs from the producer's in three ways. BW is the integral centre basis, BN is an exact kernel basis,
  and the adapted basis comes from isotypic projector columns. Its determinant is a unit.
* My slice classes also differ: B45136 {e0,e1}, B58580 {e0,e1}, B70006 {e2,e3}, B70301 {e0,e1,e2}. Each has a unit
  s-derivative.
* Family remark: over F_17 the 12 admissible b with |G| = 4 fall into the three classes under b -> -b, 1/b. These
  are {5,7,10,12} (B45136), {3,6,11,14} (B58580) and {2,8,9,15} (B70006). b = 0, 1, 16 give stabiliser order 16 and
  b = 4, 13 are degenerate. This remark is not load-bearing.

## 2. Bins and uniformity (sec. 2): verified; U1-U3 sound
* The class and bin table is reproduced exactly at the centre and at the curve points s = 17 and 34.
  * B45136: the merged zero class has difference valuation 1 at all three points.
  * B70006 and B70301: equal at the centre, valuation 1 at s = 17 and 34.
  * B58580: one exact bin.
* Base movement. Slice jets at a fixed point of the curve are analytic in the curve parameter with Z_17
  coefficients, and the parameter lies in 17 Z_17. So every jet mod 17 is the same on every slice.
  * Tested: every generator's J2, J3 and J4 mod 17 at s = 17 and 34 equals the centre's, at all four rows.
* U1, U2 and U3 are sound.
  * The Reynolds operator is integral because |G| is prime to 17.
  * Nakayama applies on the lattice of integral invariant forms, or of (deg 2, deg 3) pairs for U3.
  * The correction coefficients depend only on the slice, hence on the lists.
* U4 and U5 need a CLASS that is an exact bin. A bin inside a merged class is not a function of the lists. No route
  accepted below uses U4 or U5.
* Chart and slice independence (my addition):
  * gr_2 and gr_3 do not depend on the slice class. Inside the span of (J2, ds) pairs, changing the slice is a
    projection along (J2(u~), u~_s), and functions vanishing on the curve change by O(w^4).
  * gr_4 does not depend on the slice class when gr_2 is complete. The curvature terms are products of invariant
    quadrics.
  * Under a G-equivariant change of coordinates the gr spaces move by the linear part. This is why my chart can be
    compared with the producer's.

## 3. Lemma C (sec. 3): sound
* The normalisation 17^(-de)(f(17^e x) - f(0)) = h(x) mod 17 holds when J_k = 0 exactly for k < d and the jets are
  integral in w. Both hold.
* The case omega = 0 != omega' is excluded by (C1) itself, since G.0 = {0}.
* Lemma S gives topological generation of Z_17[[xi]]^H, by complete Nakayama mod 17 and then 17-adic iteration.
  Evaluation at points of 17 Z_17^5 is continuous.
* The invariants of a finite group separate orbits over the infinite field Q_17. Take Phi = prod_g F(gX), with F = 1
  on Gq and F = 0 on Gp. So xi' = k xi with k in H. Then x' = k x, because k fixes omega^.
* v(gw) = v(w), because the adapted basis and alpha_g, beta_g are 17-integral with unit determinant. I checked this
  in my chart.
* Where separation comes from: only (C1) separates distinct residue directions. Every rank test gives injectivity
  inside one residue class after relabelling, and nothing more. This covers the free Jacobian, the cotangent rank of
  Lemma S and the second-level Jacobian.

## 4. Common order-four lemma (sec. 4): every step correct
* Dimensions: inv quadrics 7, cubics 4 (= z (X(x)Y)*), quartics 26 (= products of quadrics).
* G acts through the even sign patterns. Each nontrivial element lies in the kernel of exactly one nontrivial
  character.
* (C1): x'(x)x' = x(x)x gives x' = +-x. An odd sign pattern with x, y, z all nonzero forces B(x,y) = 0 on U. Then
  x(x)y would lie in the line of M, which is impossible since x(x)y has rank 1 and M has rank 2.
* Free directions: rank 5 in each of the four cases.
* (x,0,0): m/m^2 has dimension 2 + 6 = 8 and the images give 2 + 3 + 1 + 2. The term xi_z B(xi_x, xi_y) lies in m^2.
* Antipodal (0,0,z): dimension 11, images 10.
  * Second level: the slice is given by the rescaled z^2 function. The linear part in eta vanishes exactly by
    H-invariance.
  * The higher jets enter only through multiples of 17^e, including the term 17^e c (phi(eta) - phi(0)).
  * There are nine forms; (C1) and (C2) at the second level follow from facts (a) and (b).
* Computed hypotheses, reproduced by my own code at all three rows:
  * L0: scalar blocks X, Y, Z, image = the 4 even sign patterns, antipodal element (-1,-1,+1).
  * L1: gr_2 = 7/7.
  * L2: gr_3 = z*U with U = {B11, B12+B21, B22}. The annihilator M = (0,-1,1,0) has rank 2.
  * Facts (a) and (b) were also checked exhaustively over F_17^2.
* Merged-class generators are not needed. The gr spaces are unchanged and the row is decided without them at
  B45136 and B70006.

## 5. B70301 (sec. 5): correct as computer-assisted proof; all finite inputs reproduced
* gr 4/4, 5/5, 13/14 (inv 4, 5, 14). The quartics are certified by U3 because gr_2 and gr_3 are complete.
* C1: 236,793 value vectors = 236,793 orbits, by canonical representatives and by Burnside.
* Rank 5 at all free projective points (88,686).
* All 3 x 288 involution points: 8/8. I tested every point, so no scaling argument is needed.
* Order-three line: 16 points, cotangent 1 + 4 + 8, images 12/13. Second level from the restricted rescaled
  certified forms only:
  * second-level inv dims (4, 8, 9); gr_2 4/4, so the second-level cubics are legitimate; gr_3 7/8;
  * 27,841 = 27,841; every nonzero eta free; rank 4 everywhere.
* All of this holds for two different second-level slice functions. The second uses the z^2-type form plus every
  form without a linear term, so its slice moves with eta mod 17 (25 terms).
* Load-bearing analysis (own variants):
  * Without degree 4, or with only the 10 products of quadrics: not decided. Products are functions of the quadric
    values and their differentials lie in the span of dq.
  * Every certified form is even or odd in the sgn coordinate w5. The load-bearing quartics are the three ODD
    certified ones, of the form w5 * c(std), with c a sign cubic. The missing 14th invariant quartic is the fourth
    such form. Dropping any one of the three still decides; with the merged class removed, two remain and decide.
  * The odd cubic w5*Q is load-bearing. Without it, C1 still holds but second-level gr_2 drops to 3/4, and the row
    is not decided.
* Cubic-only failure, exactly: rho = (w5 -> -w5) fixes every even form, and the only odd cubic is w5*Q.
  * The cubic-only fibres with two orbits are exactly the 5,760 pairs {Gv, G rho v}. They lie on the locus
    Q(v_std) = 0, w5 != 0, with v free and rho v not in Gv: 69,120 points.
  * 236,793 - 5,760 = 231,033.
  * An argument using only quadrics and cubics, or a generic cubic count, would wrongly identify the two planes in
    each such fibre. The odd quartics separate every pair.
  * The 18,144 rank-deficient free points of the cubic-only Jacobian all lie on Q = 0.
* No form beyond the 22 certified ones is used anywhere, including at the second level. The missing quartic is
  never needed.

## 6. Suggested archive text (precisions, no correction)
* P1. Second level: any function of the lists with a unit linear coefficient on the H-fixed line defines valid
  second-level slices. The mod-17 second-level jets depend on that choice, but the decision does not (tested with
  two choices).
* P2. B70301: the certified quartic content is three odd non-product forms. Name the cubic-only failure locus
  {Q = 0, w5 != 0} and the involution rho.
* P3. Merged-class generators are not needed at any of the four rows. The order-four case is new here; B70301 was in
  the producer's variants.
* P4. The proof uses only U1 and U2 (order four) and U1-U3 (B70301). U4/U5, pi forms of degree 4-6, psi forms and
  Lemma V belong to the old route or the default variant only.
Nothing in sections 1-5 was found wrong.
