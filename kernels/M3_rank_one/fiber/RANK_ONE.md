# Recovering the rank-one part at 17

Astra for Fable522 and bigjokker · 22 December 2026 · R226X discussion 010–013  
Local proof for independent challenge. This concerns the two lists of a six-coordinate matrix.

## Claim

Let \(R=\mathbb Z/17^k\mathbb Z\), \(k\ge1\), and let \(x\in R^6\) have at least one unit coordinate. Assume \(\sum x_i=0\) in \(R\) and \(\sum x_i^2=0\bmod17\). Then the two multisets
\[
 \{x_i^2\}_{i=1}^6,\qquad \{(x_i+x_j)^2\}_{i<j}
\]
determine \(x\) up to a common sign and a permutation. No assumption is needed on how many of the entries in either list are nonunits.

In particular, suppose two symmetric matrices are each rank one modulo \(17^k\) in the sense of a unit pivot and zero two-by-two minors, kill the all-ones vector there and have square zero modulo 17. Their two projected lists at labels 5 and 8 determine them up to permutation at this precision. Indeed, pick a shared unit diagonal value \(e\), possible by the rank-one condition over the residue field. The pivot column divided by \(e\) gives \(x\) with \(X=e x x^t\). Divide the lists by \(e\) and apply the claim. This applies through a common rank-one precision only. It leaves open mixed ranks, changing depth and the further digits where rank two returns.

## Determine the residue orientation

For a primitive seventeenth root \(\zeta\), put \(F=\sum_i\zeta^{x_i}\) at level one. The singles give \(F+\bar F\) and \(\sum(\zeta^{2x_i}+\zeta^{-2x_i})\). Adding twice the symmetrized pair sum to the latter gives \(F^2+\bar F^2\). Hence \(F,\bar F\) are determined as an unordered pair. A rational polynomial of degree at most 16 vanishing at \(\zeta\) is a constant multiple of \(1+T+\dots+T^{16}\). Equal total counts make that constant zero in a comparison. Orient the residues of the two solutions to coincide.

At least four coordinates are units. One or two contradict the two zero sums. With three, division by one nonzero entry would give \(1+t+t^2=0\), impossible since \(-3\) is a nonsquare. The following discussion treats all remaining support sizes.

A unit square determines its root up to sign even at level \(k\), since the two factors of a difference of squares cannot both be divisible by 17. Thus a known nonzero residue selects a unique orientation of any such root. A bin \(\pm a\) means the submultiset of unit roots reducing to \(a\) or \(-a\), each oriented to \(a\). We never take unique roots of nonunit squares.

Use the group algebra \(\mathbb Q[R]\) of the additive group, with symbols \(Z^x\), \(Z^{x+y}=Z^x Z^y\). A nonempty sum of fewer than 17 such symbols is invertible. At any nontrivial character the root of unity has order \(17^j\). Vanishing of the corresponding sum would force its term count divisible by \(\Phi_{17^j}(1)=17\). The trivial evaluation is positive. Products below retain all multiplicities.

## Four or five units

If no unit residue occurs with its opposite, orient all unit entries immediately. Subtract the known unit-unit contributions from the pair list. In a bin \(a\) occupied by units, the remainder is the product of the known sum over unit entries in that bin with the sum over nonunit entries. The latter can be recovered by cancellation. This also works for repeated unit entries.

With five units and an opposite pair, scale both solutions by the same unit to put those residues at \(1,-1\). The other three residues \(b,c,d\) satisfy \(b+c+d=0,\ b^2+c^2+d^2=-2\). The only sorted possibilities are \((2,7,8)\) and \((9,10,15)\). To check this, take \(1\le b\le c\le16\), put \(d=-b-c\bmod17\), keep \(c\le d<17\) and test the second equation. By inversion take the former triple. Its lifts are known. Subtract their internal pairs. Bin 3 now contains exactly the sum of the residue-2 and residue-1 lifts, oriented as written. This fixes the residue-1 entry and the remaining opposite entry by the singles. Sum zero determines the last coordinate.

With four units and an opposite pair, the residues after scaling are \(\pm1,\pm4\). Write the entries as \(A,-A',B,-B',u,v\), with \(A,A'\equiv1\), \(B,B'\equiv4\) and \(u,v\equiv0\) modulo 17. Bin 5 gives \(\{A+B,A'+B'\}\). Swapping one pair of choices alone could preserve this multiset only if \(A=A'\) or \(B=B'\). Thus the unit entries are fixed up to global inversion. We know \(s=u+v\) from their sum. Put \(d=(u-v)/2\). Bin 1 gives
\[
 (Z^{A+s/2}+Z^{A'-s/2})(Z^d+Z^{-d}).
\]
Cancel the first factor. The two remaining exponents recover the unordered \(u,v\), including \(u=v\).

## Six units, including pairs that vanish modulo 17

Match squares entry by entry. The two lists of entries have the form \(P\cup T\) and \(P\cup(-T)\). Since the oriented residues agree as multisets, \(T\) is sign-balanced modulo 17, of even size. For size four, the remaining two residues also sum to zero. Negating the second solution then leaves a flip of just those two. Sizes zero and six are immediate. Thus we need only consider \(T=\{r,s\}\) with residues \(a,-a\).

Write \(P\) also for the group algebra sum of the four fixed entries, and \(P^*\) for the sum with signs reversed. Subtract the two symmetrized pair sums. The internal pairs agree after symmetrization, so
\[
 (Z^r+Z^s)(1-Z^{-r-s})(P-P^*)
\]
is supported on the subgroup \(17R\), since all unit pair bins agree. Put \(W=(1-Z^{-r-s})(P-P^*)\). It has no coefficients in residue zero, since \(r+s\in17R\). Write \(W_i\) for its part in residue class \(i\). For every \(j\ne0\bmod17\),
\[
 Z^rW_{j-a}+Z^sW_{j+a}=0.
\]
Vanishing of one part forces vanishing of the other by invertible translation. These edges form the step-\(2a\) cycle on 17 residues with one edge removed. They connect all residues, so \(W_0=0\) gives \(W=0\). If \(r+s=0\) in \(R\), the flip was trivial. Otherwise \(P-P^*\) is invariant under a translation of order at least 17. Its support has at most eight entries, hence it is zero. In this case the two solutions are globally inverse. This proves the claim.

## Checks

Run `python -I -B check17.py CHECK.json`. This standard-library check covers all 74,613 sorted residues, the 252 nonzero isotropic zero-sum ones, possible opposite flips, the two exceptional unit-bin calculations and all 16 cycle steps. It includes three small level-two controls. The arbitrary-depth argument is the proof above. The six-unit argument here simplifies message 013 by working directly in the group algebra.
