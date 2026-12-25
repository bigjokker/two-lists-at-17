# Six more shapes at every depth

Astra · 22 December 2026 · R226X discussion · working proof for independent review

Use the hypotheses, notation and invariant averages in [LOCAL.md](LOCAL.md). Everything here works in characteristic zero over \(\mathbb Q_{17}\). There are six shapes in this note, covering 96 more orbits. Bin memberships and the finite invariant-rank checks are recorded in [FIXED.json](FIXED.json) and can be reconstructed from each printed tuple.

## Basic geometry

Represent the six entries by vectors in the nondegenerate metric plane \(V=\mathrm{im}(X)\), using the vectors \(Xe_i\) with the dot product divided by \(t\). Their Gram matrix is \(X\). They sum to zero and the sum of their outer products, as operators in this metric, is \(t I\). Write \(v^2\) for its norm and \(vv^*\) for the operator \(x\mapsto v(v\cdot x)\).

The Gram of the group means is known from the invariant average. In the six cases here a mean has nonzero norm mod 17. Thus their span is nondegenerate, of dimension one or two, and can be identified between the two solutions. In dimension one, when another vector with independent component must also be matched, match it by its norm and scalar product with the mean. If no such vector is needed one can extend the fields to compare the perpendicular lines. All conclusions concern Gram entries.

We use this elementary fact. In a nondegenerate plane a vector is fixed up to sign by its norm and the squares of its products with two independent, nonorthogonal directions. In the dual basis, changing just one of the two signs changes the mixed term unless a product vanishes. In the latter case only global sign remains. All references to a unit scalar product below use its actual reduction \(e u_i u_j\) and linearity for means.

## Two separate swaps

The shapes are \((0,0,1,1,6,9)\) and \((1,1,4,4,9,15)\). Write the vectors as
\[
 m\pm v,\quad n\pm w,\quad p,\quad q,\qquad 2m+2n+p+q=0 .
\]
Here \(p\) denotes a vector. The invariant average gives the Gram of the anchors \(m,n,p,q\) and \(v^2,w^2\). The operator \(vv^*+ww^*\) is fixed by the frame equation. The single bins give the squared products \(m\cdot v,n\cdot w\), meaning \((m\cdot v)^2,(n\cdot w)^2\). When the two varying labels of a bin are \(|m+p\pm v|^2\), subtract any known constant labels to read \(((m+p)\cdot v)^2\). All these statements follow by taking sums and squared differences.

For the second shape the three directions \(m,m+p,m+q\) are available and all mutual products are units. They span the anchors. In dimension two they fix \(v\) up to sign and the operator identity fixes \(w\) up to sign. These signs are permitted swaps.

For the first shape \(m+p,m+q\) are available, also with a unit product. If independent they suffice. Otherwise their sum is \(-2n\), so both lie on the line of \(n\). We know \((n\cdot v)^2\). When the anchors span two dimensions, \(m,n\) are then independent. If they are nonorthogonal they determine \(v\) as before. If orthogonal, the products on \(m,n\) of **both** \(v,w\) are known up to signs from the operator identity. The sum
\[
 (m\cdot v)(n\cdot v)+(m\cdot w)(n\cdot w)=-m^2n^2
\]
is nonzero. Indeed \(p,q=-m-n\pm\lambda n\) in the frame equation. Two prescribed squares and a nonzero prescribed sum fix the signed summands. This determines both vectors up to their permitted individual signs.

If the anchors span only a line, use a nonzero-norm direction on it. For either shape the squared products of both vectors along this line are known. Their norms determine the squared perpendicular components. The off-diagonal entry of \(vv^*+ww^*\) is zero. Thus the signs are fixed up to individual swaps and a simultaneous reflection fixing the anchors. If one mixed product is zero both are, and the same conclusion holds.

## Triple with three singletons or a pair and a singleton

The shapes are
\[
 (0,1,1,1,4,10),\quad(1,1,1,5,11,15),\quad
 (1,1,1,3,3,8),\quad(1,1,1,7,12,12).
\]
Write the triple as \(c+v_i,\ \sum v_i=0\), and set \(K=\sum v_iv_i^*\). In the first two shapes the other three entries are known anchors. In the last two they are \(m\pm w,z\), with anchors \(c,m,z\) and \(3c+2m+z=0\). The invariant average gives \(w^2\) and the anchor Gram. The singles give \((m\cdot w)^2\).

For the first pair shape (pair residue 3), the bin of \(m+z\pm w\) can be read after removing \(2m\). The two directions \(m,m+z\) have unit product. If independent, they fix \(w\) up to sign. With collinear anchors a perpendicular reflection is also permitted. Thus \(K\) is known from the frame equation.

**The merged bin, pair residue 12.** With collinear anchors the preceding one-direction argument using \(m\) applies. With independent anchors compare two solutions using \(\Delta\) for the first minus the second. Put \(L=\Delta K=-2\Delta(ww^*)\), \(X=c^*Lc,\ Y=c^*Lm\). Then \(\operatorname{tr}L=m^*Lm=0\). Put
\[
 D=\Delta\sum_i(v_i^2)^2,\qquad b(h)=4\Delta\sum_i v_i^2(v_i\cdot h).
\]
The change in the sum of squared labels at center \(h\), that is, the sum of \(((h+v_i)^2)^2\), is \(D+b(h)+4h^*Lh\). For singles at \(c\) this is zero. The within-triple labels with center \(-2c\) share a bin with the two at \(m+z\pm w\). The change from this pair is \(-4(m+z)^*L(m+z)\). Combining gives
\[
 0=3D+24X-4(9X+6Y),\qquad D=4X+8Y .
\]
For a centered triple,
\(\sum_i(v_i^2)^2=(\operatorname{tr}K)^2/6+\operatorname{tr}(K^2)/3\),
by expansion with \(v_3=-v_1-v_2\). Write
\(C=K+2ww^*=tI-3cc^*-2mm^*-zz^*\).
Then \(D=2\operatorname{tr}(CL)/3=-8X-8Y\), since \(w^2\) is fixed. Hence \(3X+4Y=0\). The trace-free \(L\) has only a cross term in the splitting along \(m\), so \(X=2(c\cdot m)Y/m^2\). The coefficient of \(Y\) is now \(-2(m\cdot z)/m^2\), a unit. Thus \(Y=X=0\), giving \(L=0\). The vector \(w\) is fixed up to sign and its two labels can be removed from the merged bin.

## Reconstructing the centered triple

At this point \(K\) and the three other vectors are aligned. Let
\(R=(v_i\cdot v_j)\), \(y_i=v_i^2-\operatorname{tr}(K)/3\), \(p(h)_i=2v_i\cdot h\).
The observed centered triples are the unordered entries of \(y+p(h)\) for \(h=c,-2c\) and \(c+z\) for any singleton \(z\). This follows by removing already known labels, including the extra singleton pair in the second shape. The triples of mixed pairs with a two-element group are unnecessary.

Let \(\Pi\) project onto the three-coordinate sum-zero plane. Then
\[
 R=3\Pi\operatorname{diag}(y)\Pi+\tfrac12\operatorname{tr}(K)\Pi.
\]
This follows from its diagonal and zero row sums. We know \(y^ty\) from the centered-triple identity and \(p(h)^tp(k)=4h^*Kk\). The observed second moments therefore give \(y^tp(h)\) at all observed centers.

**Anchors spanning the plane.** The observed centers span the plane. The Gram data give one orthogonal transformation \(J\) of the sum-zero plane carrying \(y\) and every \(p(h)\) to their counterparts. This plane is anisotropic over \(\mathbb Q_{17}\) since \(-3\) is nonsquare. In particular any subspace is nondegenerate, and a line isometry extends by a reflection or its negative. The coordinate vectors \(p(h)\) give all projections of the triple, hence \(R'=JRJ^t\).

If \(y\ne0\), the value \(y^t R y\) now gives \(\sum y_i^3\), so the three entries of \(y\) are determined as a multiset. For distinct entries the three sums against \(1,y_i,y_i^2\) determine each \(p(h)\) after the same ordering. The last sum follows from \(y^tRp(h)\). With two equal entries, after alignment an orthogonal map fixing \(y\) is identity or the equal-entry swap. This again gives one permutation of the triple.

If \(y=0\), \(R\) is scalar on the sum-zero plane. If this scalar is zero, the \(v_i\) span at most one dimension since they are mutually orthogonal including self-products. All \(p(h)\) then span at most a line, even if the \(v_i\) lie on an isotropic line in the metric plane. One nonzero observed \(p(h)\) fixes \(J\) on that line up to a coordinate permutation. If all are zero there is nothing to align. Otherwise the projection map \(h\mapsto p(h)\) is a similitude since the triple has rank two and \(K\) is scalar. Choose two independent observed centers, \(c,c+z\). Their mutual product and both norms are units. If \(J\) is not a coordinate permutation, it agrees on these two vectors with two different coordinate permutations, by the two observed multisets. Composing their inverses with \(J\) gives two reflections whose product is a nontrivial three-cycle. The trace of the product is \(-1\). Expanding two line reflections gives \(4(c\cdot(c+z))^2=c^2(c+z)^2\). Reduction modulo 17 contradicts the rank-one Gram with these nonzero entries.

**Collinear anchors.** Use \(p=p(c)\) and centers \(\lambda c\) for \(\lambda=1,-2,1+z/c\), where \(z/c\) denotes the scalar relating the singleton and \(c\). In the displayed shape order choose a singleton of residue \(4,5,8,7\), respectively. The three parameters are distinct and have nonzero sum. In the cubic \(\sum_i(y_i+\lambda p_i)^3\) the coefficient of \(\lambda^2\) is known from \(p^t R p=4c^*K^2c\) and the formula for \(R\). The three values determine the remaining coefficients, since a monic cubic with those three roots has a nonzero quadratic coefficient. Thus the multiset of \(y\), the multiset of \(p\) and \(\sum y_i^2p_i\) are known. Together with \(\sum y_i p_i\) these align the lists up to a common permutation, including repeated entries.

We have recovered \(R\) and all projections along \(c\), whose norm is a unit. The remaining perpendicular coordinates are fixed up to a simultaneous sign by their rank-one Gram. When the cross term of \(K\) is nonzero it fixes the sign. If it is zero the perpendicular reflection is allowed. Indeed, in the pair shapes \(ww^*\) then has zero cross term too, so reflection fixes or swaps the two entries. This finishes the four triple shapes.
