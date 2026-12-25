# R230 four cases: B45136, B58580, B70006 (order four) and B70301 (order six)

L-Fable, 23 December 2026 UTC. Local computer- and AI-assisted work, author level, unrefereed.
Own code in `code/`; nothing from the R226X cone programs was imported, transcribed or opened. The older
decisions were opened only after the freeze recorded in `FREEZE.json` (section 7).

## 0. Claim and notation

For each target row x (an interior row: scale byte 1, so t = 1) we prove the row claim R(x) of
`claude/r229/assembly/STATEMENT.md` §4: two plane projectors P, P' over Q_17 in the residue disc of x with
equal singleton lists and equal pair lists satisfy P' = g P g^T for a permutation g in G = Stab(x).

Labels are e_i (six) and e_i + e_j (fifteen, written pij); v_lambda(P) = lambda^T P lambda. A *class* is the set
of labels of one list whose values at x have one residue mod 17. For every target row the residues of the
classes of one list are pairwise distinct, so the list entries of a class are exactly the list entries with
that residue; every symmetric function of them is a function of the two lists.

## 1. Binding, groups, centres, charts (code/lf_rows.py, out/JETS_D4.json)

* Records are read from `bot_work/after228/base/REPS.bin` (sha256 in `SOURCE_BINDINGS.md`) at byte offset 22 B.
  Each row is checked to be a symmetric idempotent over F_17 with x1 = 0, trace 2 and rank 2.
* G is the full stabiliser, found by testing all 720 permutations: order 4 at the three order-four rows,
  order 6 at B70301.
* A rational G-fixed centre W0 is proposed (from the hand analysis below) and verified: its projector P0 is
  17-integral, reduces to the recorded row entry by entry, kills 1 and is fixed by every element of G.

| row | G | centre W0 (rational basis) |
|---|---|---|
| B45136 | {id, (45), (01)(23), (01)(23)(45)} | (1,-1,5,-5,0,0), (0,0,0,0,1,-1) |
| B58580 | {id, (45), (01)(23), (01)(23)(45)} | (3,-3,1,-1,0,0), (0,0,0,0,1,-1) |
| B70006 | {id, (01), (23)(45), (01)(23)(45)} | (1,-1,0,0,0,0), (0,0,1,-1,2,-2) |
| B70301 | diagonal S3 on {0,1,2} and {3,4,5} matched by i <-> i+3 | (2,-2,0,-1,1,0), (2,0,-2,-1,0,1) |

The three order-four rows are one family up to relabelling: W(b) = <(1,-1,b,-b,0,0), (0,0,0,0,1,-1)> with
b = 5 (B45136), b = 1/3 (B58580) and b = 2 (B70006, after the relabelling 0,1,2,3,4,5 -> 2,3,4,5,0,1). Over F_17
the admissible b (|G| = 4 exactly, nondegenerate) fall into three classes under b -> -b, 1/b, which are these
three rows. B70301 is W(theta) = {(v, theta v) : v in the sum-zero vectors of F^3} with theta = -1/2.

**Chart.** BW = two rows of P0, BN = three rows of I - J/6 - P0, chosen independent mod 17; BW BN^T = 0 exactly,
the five rows reduce to a basis of the sum-zero space mod 17 and both Gram determinants are 17-units. Then
t -> rowspace(BW + t BN), t in 17 Z_17^(2x3), is a bijection onto the residue disc (a plane reducing to W0 has a
Z_17-basis A BW + B BN with A invertible and B = 0 mod 17; take t = A^-1 B). G acts linearly:
BW R_g^T = alpha_g BW, BN R_g^T = beta_g BN and t -> alpha_g^-1 t beta_g.

**Adapted coordinates.** T = T^G + T' with T^G of dimension one at all four rows (a fixed curve) and T' the sum
of the nontrivial isotypic parts (dimension five); t = s E0 + sum w_i E_i with integral basis vectors whose 6 x 6
determinant is a 17-unit. Order four: T' = X + Y + Z with X, Y two-dimensional and Z one-dimensional, each
an isotypic part of one of the three nontrivial characters; the antipodal involution s (three transpositions,
-1 on W0) acts by -1 on X and Y and +1 on Z. Order six: T' = std + std + sgn.

**Slice coordinate.** For a class C that is one G-orbit, u~ = sum over C of v_lambda has derivative along E0
that is a 17-unit (B45136: {p02,p13}, 30/169; B58580: {p03,p12}, 2/25; B70006: {p02,p03,p12,p13}, 8/25;
B70301: the six unmatched pairs, -2/25). Hence (u~, w) are Z_17-analytic coordinates on the whole residue disc:
the map (s, w) -> (u~(s, w), w) has invertible linear part mod 17 and integral coefficients, so it is a bijection
of 17 Z_17^6 onto (u~(W0) + 17 Z_17) x 17 Z_17^5 by the 17-adic inverse function theorem. G acts trivially on u~
and linearly on w. Every *slice* {u~ = sigma} is G-stable, is the graph s = s_sigma(w), and meets the fixed curve
(w = 0) in exactly one point y0(sigma). Two planes with equal lists have equal u~, so they lie on one slice.

## 2. Exact bins on the fixed curve and the uniformity rules

Along the fixed curve (the planes with w = 0) labels of one G-orbit have equal exact values. Other coincidences
inside a class were computed from the exact curve series (one variable s, exact through degree 6, out/JETS_D4.json
`classes`) and from closed forms:

| row | class | exact bins on the curve | value difference along the curve |
|---|---|---|---|
| B45136 | pairs, residue 0 | {p01}, {p23}, {p45} (value 0 on the whole antipodal stratum) and {p24,p25,p34,p35} | (2b^2+1)/(2(1+b^2)); simple zero at b^2 = -1/2, a 17-adic point not in Q; -51/52 at the rational centre |
| B58580 | pairs, residue 0 | {p01}, {p23}, {p45} only | none (one exact bin) |
| B70006 | pairs, residue 6 | {p04,p05,p14,p15} and {p24,p35} | simple zero exactly at the rational centre (s-derivative -1/5) |
| B70301 | pairs, residue 16 | {p03,p14,p25} and {p34,p35,p45} | simple zero exactly at the rational centre theta = -1/2 (s-derivative 2/45) |

All other classes of the four rows are single G-orbits. The three antipodal labels e_i + e_s(i) have value 0 at
every s-fixed plane (s = -1 on the plane, so the label is orthogonal to it); they form one exact bin.

A class with two exact bins is **merged**: it is exact only at the point of the curve where the difference
vanishes (the *exact centre*: irrational for B45136, the rational centre for B70006 and B70301).

**Uniformity rules.** The slice through a plane has its own fixed point y0(sigma), which moves along the curve.
A mod-17 leading form h of degree d may be used on every slice only if, on every slice, some function of the
lists has exactly vanishing jets of degree < d at y0(sigma) and degree-d jet reducing to h. Since every jet at
y0(sigma) is a power series in (sigma - sigma0) with Z_17 coefficients, all jets mod 17 are the same on every
slice; what must be uniform is the exact vanishing. We use only the following rules, each valid on every slice:

* (U1) **Degree two.** Every function of the lists is G-invariant, so its linear part on T' (no invariant vectors)
  vanishes exactly. Its degree-2 jet is a legitimate leading form. This includes power sums over merged classes.
* (U2) **Degree three** when gr_2 is complete (all invariant quadrics). At every y0(sigma) the Z_17-span of the
  degree-2 jets of the generators reduces onto the invariant quadrics mod 17, so it is the whole lattice of
  integral invariant quadrics (Nakayama). A combination whose degree-2 jet vanishes mod 17 is corrected by a
  multiple of 17 of generators (coefficients depending on sigma, hence functions of the lists) to one whose
  degree-2 jet vanishes exactly, without changing its degree-3 jet mod 17.
* (U3) **Degree four** when gr_2 and gr_3 are complete: the same argument with the lattice of (degree 2, degree 3)
  pairs, which is then the full lattice of pairs of invariant forms. Products of two order-2 functions have
  order 4 and need nothing.
* (U4) **pi forms** sum_C L_lambda^k only for an exact bin C: then sum_C (v_lambda - c_C(y0(sigma)))^k, with
  c_C(y0(sigma)) a function of sigma, has exact order k on every slice. Never for a merged class.
* (U5) **Lemma V** (first-order sub-classes at a direction) only for exact bins, for the same reason.

At a merged class away from its exact centre the two bins have values differing by an amount of valuation f
along the curve. A pi form or Lemma V on the merged class needs f > e (the depth of the normal displacement).
Our proofs never use (U4) or (U5) on a merged class. The order-four proofs use only (U1) and (U2). B70301 uses
(U1)-(U3), and (U4)/(U5) on exact bins only where a check needs them (section 5).

**Slice jets.** The jets are computed on the central slice {u~ = u~(W0)}: s = delta(w) is solved by Newton
iteration in exact series (two iterations reach degree 4), and all 21 labelled values are series in w. The
computation is exact over Q (Fractions) and separately over F_17; the reduction of the Q series equals the F_17
series (`Q_reduces_to_F17`). Through degree 3 the slice jets do not depend on the curvature of the slice (a
function vanishing on the curve changes by O(w^4) when s moves by O(w^2)); in degree 4 the substitution matters
and is done exactly.

Generators: p_(C,k) = sum_(lambda in C) (v_lambda - c)^k, k = 1, ..., |C|, for every class C (c = the exact centre value
of the first label). gr_2 = span of the degree-2 jets mod 17; gr_3 = degree-3 jets of the combinations with zero
degree-2 jet (products of generators have order >= 4); gr_4 = degree-4 jets of the combinations with zero degree-2
and degree-3 jets, plus products of two gr_2 forms. Invariant dimensions come from Reynolds averaging over G.

| row | invariant dims (deg 2, 3, 4) | gr_2 | gr_3 | gr_4 | ranks over Q at W0 (J2, J2+J3) |
|---|---|---|---|---|---|
| B45136 | 7, 4, 26 | 7 complete | 3 | 26 complete (products) | 7, 10 = mod 17 |
| B58580 | 7, 4, 26 | 7 complete | 3 | 26 complete (products) | 7, 10 = mod 17 |
| B70006 | 7, 4, 26 | 7 complete | 3 | 26 complete (products) | 7, 10 = mod 17 |
| B70301 | 4, 5, 14 | 4 complete | 5 complete | 13 (10 products + 3) | 4, 9 = mod 17 |

The certification of the degree-3 and degree-4 forms uses completeness (U2, U3), which is uniform on the curve;
the equal ranks over Q at the rational centre are recorded only as a control.

## 3. Lemma C on the slices (own formulation)

Fix a slice, its fixed point y0 and coordinates w in 17 Z_17^5 (G linear). Let Lambda be a set of mod-17 forms
on T' each legitimate on every slice (section 2). For f with leading form h in Lambda of degree d (value at y0
subtracted) and w = 17^e x: 17^(-de) f(w) = h(x mod 17) mod 17.

* (C1) For omega, omega' in T'(F_17), not both zero: h(omega) = h(omega') for all h in Lambda implies omega' in G omega.
* (C2) For every nonzero omega with stabiliser H in G, either **Lemma S at omega**: the reductions
  h(omega + xi) - h(omega), h in Lambda (and Lemma V forms of exact bins) span the cotangent space m/m^2 of
  F_17[[xi]]^H; or the **second level**: the same lemma holds for (H, the rescaled functions at omega).

**Lemma C.** (C1) and (C2) imply: two planes of the disc with equal lists are G-related.

*Proof.* Equal lists give equal u~, so one slice; coordinates w, w'. If both are 0 the planes coincide. Otherwise
put e = min(v(w), v(w')) >= 1, w = 17^e x, w' = 17^e x', omega = x, omega' = x' mod 17 (not both zero). Each f takes
equal values, so h(omega) = h(omega') for h in Lambda, and (C1) gives omega' = g omega. Replace P' by g^-1 P' (a
vertex permutation; same lists; G is linear on w, so now x' = omega mod 17). Let H = Stab(omega), omega^ an H-fixed
lift of omega (average any lift over H), xi = x - omega^, xi' = x' - omega^ in 17 Z_17^5. The rescaled functions
f^[e](xi) = 17^(-de) f(17^e (omega^ + xi)) are power series in xi over Z_17 with reduction h(omega + xi) - h(omega)
(after subtracting the common constant) and take equal values at xi and xi'. Lemma S at omega means these generate
Z_17[[xi]]^H topologically (graded Nakayama mod 17, then 17-adic approximation; |H| is prime to 17), so the two
evaluation maps agree on Z_17[[xi]]^H and xi' = k xi for some k in H; then P' = k P after the relabelling. The second
level is the same argument one step down. Every map applied to a plane is a permutation of the six coordinates;
the scalar c relating omega and c omega is never applied to a plane. QED

For H = 1, Lemma S at omega is: the Jacobian of the reductions at xi = 0 has rank 5 mod 17; then the rescaled map
is injective on 17 Z_17^5 by the 17-adic inverse function theorem. For |H| = 2 (respectively 3) the cotangent space
is spanned in degrees <= 2 (respectively <= 3) by Noether's bound.

**Classes of directions.** omega and c omega (c a unit) give equivalent tests (substitute xi -> xi/c; Lemma V
sub-classes scale with c), and g omega gives the conjugate test. Programs test every point or one representative
per projective point, as stated in each output.

## 4. The common lemma for the three order-four rows

**Hypotheses** (machine-checked for each row in `out/ORDER4.json`, keys L0, L1, L2):

* (L0) G is a Klein four group acting on T' = X + Y + Z (dimensions 2, 2, 1) by scalars through three distinct
  nontrivial characters. Hence the image of G is exactly the set of sign patterns (eps_X, eps_Y, eps_Z) with
  product +1; the antipodal s is (-1, -1, +1).
* (L1) gr_2 is the space of all invariant quadrics: x_i x_j, y_i y_j (three each) and z^2.
* (L2) gr_3 = { z B(x, y) : B in U } for a three-dimensional space U of bilinear forms on X x Y, and the
  annihilator of U in X (x) Y is spanned by a tensor M of rank 2.

The degree-3 forms are legitimate on every slice by (U2), because of (L1). No other form is used.

Two facts about U follow from rank M = 2. (a) For x != 0 the map U -> Y*, B -> B(x, .) is onto: its kernel on all
bilinear forms is K_x = { xi (x) eta : xi(x) = 0 }, and K_x inside U = M-perp would mean xi^T M eta = 0 for all eta,
so M^T xi = 0 and xi = 0. Similarly B -> B(., y) is onto X* for y != 0. (b) For x, y != 0 some B in U has
B(x, y) != 0, otherwise x (x) y would be a multiple of M, which has rank 2.

**(C1).** Let omega = (x, y, z) and omega' = (x', y', z') have equal values of gr_2 and gr_3, not both zero. The
quadrics give x' (x) x' = x (x) x, so x' = eps_1 x, and likewise y' = eps_2 y, z' = eps_3 z. If one of x, y, z is
zero, choose its sign so that eps_1 eps_2 eps_3 = 1; then omega' = g omega by (L0). If x, y, z are all nonzero and
eps_1 eps_2 eps_3 = -1, every cubic changes sign: z B(x, y) = -z B(x, y), so B(x, y) = 0 for all B in U,
contradicting (b). (If omega' = 0 the quadrics force omega = 0.)

**(C2), free directions.** omega is free exactly when at least two of x, y, z are nonzero (a nontrivial element
has two signs -1 and fixes omega only when both of those blocks vanish). Gradients: d(x_i x_j) span X* when x != 0,
d(y_i y_j) span Y* when y != 0, d(z^2) = 2 z dz, d(z B(x, y)) = B(x, y) dz + z (B(., y) dx + B(x, .) dy).
All three nonzero: rank 5 from the quadrics. z = 0: X* + Y* from the quadrics and B(x, y) dz with some B(x, y) != 0
by (b). y = 0: X* and dz from the quadrics, z B(x, .) dy spanning Y* by (a). x = 0: symmetric. Rank 5 everywhere.

**(C2), the two non-antipodal involutions.** The element (+1, -1, -1) fixes omega = (x, 0, 0), x != 0; it is +1 on
xi_x and -1 on (xi_y, xi_z), so m/m^2 has basis xi_x1, xi_x2 and the six quadratic monomials in (xi_y, xi_z), dimension 8.
Images: x_i x_j -> x_i xi_xj + x_j xi_xi (spanning the two linear coordinates); y_i y_j -> xi_yi xi_yj (three);
z^2 -> xi_z^2; z B(x, y) -> B(x, xi_y) xi_z modulo m^2, which by (a) gives xi_y1 xi_z and xi_y2 xi_z. Total 8: Lemma S
holds. The element (-1, +1, -1) at (0, y, 0) is symmetric, using B(., y).

**(C2), the antipodal directions** omega = (0, 0, z), z != 0, H = <s>. Here m/m^2 has dimension 1 + 10 and the images
span 1 + 9 (the cross terms come only from the three cubics), so Lemma S fails, as Lemma M forces. Second level:
the rescaled z^2 function (z + xi_z)^2 - z^2 has linear part 2 z xi_z, a unit multiple of the H-fixed coordinate; it
defines the second-level slices, with transversal coordinates eta = (a, b) = (xi_x, xi_y) on which s acts by -1. On
a second-level slice every second-level function has no linear part in eta (H-invariance), so its degree-2 jet is
legitimate (U1 at the second level). The rescaled x_i x_j, y_i y_j and z B(x, y) have no linear term in xi_z, so the
slice substitution does not change their degree-2 jets: a_i a_j, b_i b_j and z B(a, b), B in U (nine forms).
* (C1) at the second level: equal values give a' = eps_1 a, b' = eps_2 b and B(a', b') = B(a, b); if a, b != 0 and
  eps_1 eps_2 = -1 then B(a, b) = 0 for all B in U, contradicting (b). So eta' = +-eta, and -1 = s is in H.
* (C2) at the second level: s fixes no nonzero eta, so every direction is free; the Jacobian of the nine forms at
  (a, b) != 0 has rank 4 (both nonzero: from the squares; b = 0: X* from a_i a_j and z B(a, .) db onto by (a); a = 0:
  symmetric).

So Lemma C holds at the antipodal directions, (C2) holds everywhere and Lemma C proves R(x) for the row. QED

**Machine controls of the hand lemma** (`out/ORDER4.json`; same numbers at all three rows): 355,113 value
vectors of the ten forms on F_17^5 = 355,113 G-orbits (Burnside: (17^5 + 2 * 17^2 + 17)/4); Jacobian rank 5 at all
1,419,264 free points; cotangent rank 8 of 8 at all 288 + 288 points of the two non-antipodal strata; 10 of 11 at
the 16 antipodal points; second level at (0, 0, 1): nine forms, 41,761 value vectors = 41,761 +-orbits on F_17^4,
Jacobian rank 4 at every nonzero point, and the annihilator of the nine forms in Sym^2 has rank 4. In the program's
coordinates U = {B_11, B_12 + B_21, B_22} and M = (0, -1, 1, 0) (antisymmetric), which is what Lemma M predicts.

## 5. The order-six accident B70301 (computer-assisted, own code)

**Structure.** G is the diagonal S3; T' = std + std + sgn (program coordinates w0..w3 for the two copies of std,
w4 for sgn). The 3-cycles fix exactly the sgn line; each of the three involutions fixes a plane (one line in
each copy of std). The fixed curve is W(theta); the pair class of residue 16 is merged ({p03,p14,p25} and
{p34,p35,p45}, exact only at theta = -1/2, the rational centre).

**Forms.** gr_2 = 4 of 4 and gr_3 = 5 of 5 invariant forms, so gr_4 (13 of the 14 invariant quartics: the 10
products of quadrics and 3 more) is legitimate on every slice by (U3). The pi forms sum_C L^k (k <= 6) of the four
single-orbit classes were also computed; for k <= 4 they lie in gr_k (a consistency check of the series code).

**(C1).** Complete enumeration of F_17^5 with the 22 certified forms of degree <= 4: 236,793 value vectors =
236,793 G-orbits (Burnside: (17^5 + 3 * 17^2 + 2 * 17)/6). The forms are G-invariant (checked), so every value
vector is the value vector of exactly one orbit.

**(C2), free directions.** Jacobian rank 5 at all 1,418,976 free points.

**(C2), the involution strata.** Lemma S (cotangent rank 8 of 8: two linear and six quadratic invariants) at the
18 projective representatives of each of the three strata (all 3 x 288 points by scaling).

**(C2), the order-three line** omega = sgn direction (16 points, one projective representative). The cotangent
space of F_17[[xi]]^C3 has dimension 1 + 4 + 8 = 13 (degrees 1, 2, 3; Noether's bound) and the images span 12:
Lemma S fails. Second level: the rescaled sgn-square function has a unit linear coefficient on the fixed line and
defines the second-level slices; the slice is solved exactly through degree 4 (series over F_17 in the four
transversal coordinates, on which C3 acts without fixed vectors). Second-level invariant dimensions are 4, 8, 9 in
degrees 2, 3, 4. The second-level gr_2 is 4 of 4, so its degree-3 forms are legitimate (U2 one level down); gr_3 is
7 of 8. With these 11 forms: 27,841 value vectors on F_17^4 = 27,841 C3-orbits ((17^4 - 1)/3 + 1), and the Jacobian
has rank 4 at every nonzero second-level point (all free). So Lemma C holds at the order-three line.

**What is load-bearing** (variants in `out/variants/`, same code with switches):

| variant | decided | what changes |
|---|---|---|
| default (gr_2..gr_4, exact pi forms of degree 5 and 6, Lemma V on exact bins) | yes | |
| no pi forms of degree 5, 6 | yes | nothing |
| no Lemma V | yes | nothing |
| minimal: neither (the route of DECISIONS.json) | yes | nothing |
| minimal and no merged-class generators | yes | gr_4 12 instead of 13, second-level gr_3 6 instead of 7 |
| no degree-4 forms (gr_2, gr_3 only) | **no** | C1 231,033 vectors for 236,793 orbits; 18,144 free points of rank 4; involution strata 7 of 8; second level gr_3 4 |

So the quartic subspace actually certified suffices and is needed; the degree-5 and degree-6 observations are
licensed (exact power sums over single-orbit classes, rule U4) but not needed; no merged class enters a pi form
or Lemma V, and the row is decided even without any merged-class generator.

## 6. Dependency table

| row | route | rules | computed inputs | hand inputs | single implementation? |
|---|---|---|---|---|---|
| B45136 | Lemma C on slices + common lemma (sec. 4) | U1, U2 | gr_2 = 7, gr_3 = 3 with annihilator rank 2 (JETS_D4, ORDER4) | sections 1-4 | own code; independent of R226X |
| B58580 | same | U1, U2 | same | same | same |
| B70006 | same | U1, U2 | same | same | same |
| B70301 | Lemma C on slices; second level at the order-three line (sec. 5) | U1, U2, U3 (U4, U5 only in the default run) | gr_2..gr_4; enumerations of F_17^5 and F_17^4; Jacobians; cotangent ranks (B70301, B70301_MINIMAL) | sections 1-3 | own code; independent of R226X |

Not used anywhere: the bound 54, the bound 15, Lemma W, Lemma V'' and C1-bis, the two-regime analysis, the
R226X cone programs and records.

## 7. Comparison with the older decisions (after the freeze)

`FREEZE.json` (2026-12-23T16:45:23Z) fixes the hashes of all own code and outputs. Only then were the R226X
records `fable522/r226x/CONE2_17_a.json` and `CONE4_17_b3.json` and Opus's R229 replays
`opus/r229/slices/small/RP5_B*.json` opened, as data; `code/compare_old.py` matches them by the literal (diag, off)
of the REPS.bin record and writes `out/COMPARE.json`.

* Every shared field agrees for the routes in use (CONE2_17_a for the three order-four rows, CONE4_17_b3 for
  B70301, and the B70006 rerun in CONE4_17_b3): group order, gr_2 and gr_3 with the invariant dimensions, gr_4 and
  dimA4 where recorded, class sizes, single-orbit class sizes, number of orbits, number of value vectors (their
  "keys" = our signatures: 355,113 and 236,793), free points, points with stabiliser (592 and 880) and the verdict.
* Their stabiliser histograms (36 classes by Lemma S + 1 by Lemma C; 18 + 1 at B70301) are our strata counted up
  to conjugation: 18 projective classes on each non-antipodal involution plane (and on the three conjugate planes
  at B70301), plus the antipodal (order four) or order-three line.
* CONE2_17_a also holds an earlier B70301 entry that is **not** decided (236,473 keys for 236,793 orbits, without
  the certified quartics). The routes do not use it; it agrees with our finding that the quartics are needed.
* Forms: the R226X records use pi forms of degree 4 (order four; at B70006 in CONE4_17_b3 also two zero-class forms
  on the antipodal triple) and of degrees 5 and 6 (B70301). Opus's replays of the final program use only
  {2: 7, 3: 3} at the order-four rows and {2: 4, 3: 5, 4: 3} at B70301, exactly our minimal routes.
* **Uniformity of the older certificates.** Their single-orbit class lists exclude the merged classes (7 labels at
  B45136, 6 at B70006, 6 at B70301) and equal ours, so no pi form is applied to a merged class; their zero-class
  forms (B70006) are on the antipodal triple, an exact bin there. No free point was rank deficient, so Lemma V was
  not needed at free directions. Whether their local stabiliser tests added Lemma V forms is not recorded; in our
  implementation every stabiliser class passes without any Lemma V form, so such a use could not be load-bearing.
  We therefore find the older route **valid as a fallback** at all four rows; ours is a second, independent
  implementation.
