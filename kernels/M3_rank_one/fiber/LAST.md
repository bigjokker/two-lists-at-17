# The last two rank-one shapes

Astra · R227 correction E1 · 23 December 2026 UTC · internal draft

This copy supersedes the last step of the earlier rank-one proof. See [E1](E1.md) for the error and checks.

Continue [LOCAL.md](LOCAL.md) and [BLOCKS.md](BLOCKS.md). Use exact characteristic-zero calculations. A unit Gram product means the indicated vector product is integral with nonzero reduction modulo 17. Labels are the six squared lengths and the fifteen squared lengths of pair sums, separately. Throughout, letters with primes refer to a possible second solution with identical observed lists. We have the exact averages under the matrix stabilizer. The argument below needs no lift-by-lift branching.

### Comparing the two metric planes

All alignments can be made over one finite extension of \(\mathbb Q_{17}\). Adjoin square roots of the nonzero diagonal entries in orthogonal bases of both planes, and any further roots needed for the axes below. Both nondegenerate metric planes then admit orthonormal bases. When only a nonisotropic line has been matched, choose unit normals to extend the alignment. When two independent vectors match by their Grams, their linear identification is already an isometry. All later comparisons use bilinear products. A final equality of two Gram matrices up to a vertex permutation over the extension is an equality over the base field, since the matrices and the permutation are defined there. Use a valuation extending the 17-adic valuation whenever a reduction is taken.

## 1. Two zeros and two opposite pairs (eight orbits)

For \(u=(0,0,1,4,13,16)\) write the six vectors in three pairs
\[
 m\pm v,\quad n\pm w,\quad p\pm z,
 \qquad m+n+p=0 .
\]
The pairs are ordered by residue sets \(\{0,0\},\{1,-1\},\{4,-4\}\). The invariant block gives the Gram of the three means, the Gram of \(w,z\) and \(v^2\). The allowed flips negate \(v\) alone or \(w,z\) simultaneously. The singles give the squared products with the corresponding means. The sums of entries in the last two pairs have the two distinct residue bins \(\pm(1+4),\pm(1-4)\), each a pair of observations. Thus we know the squared products of \(m\) with \(w+z,w-z\). The latter two directions have unit norms and unit mutual product.

Align \(w,z\) by their Gram. These vectors span a nondegenerate space because \(w^2\) is a unit. If they span the plane, the two-direction argument fixes \(m\) up to sign. If they span a line, the known norm and projection of \(m\) fix it up to sign and reflection in that line. Use the simultaneous flip and a plane isometry as needed. Thus \(m,w,z\) can be aligned.

If \(m=0\), we have \(p=-n\) and the squared products of \(n\) with \(w,z\). They determine \(n\) up to the same choices because \(w\cdot z\) is a unit. The frame equation then determines \(vv^*\). If \(m\ne0\) is isotropic, the Gram with \(m\) fixes \(n\) uniquely whenever \(n\) is independent of \(m\). Indeed two choices differ by a multiple of \(m\), and equality of their norms forces that multiple to vanish. If instead all means lie on the isotropic line of \(m\), write \(n=a m,\ p=(-1-a)m\). Both products of \(m\) with \(w,z\) are nonzero, since an isotropic line equals its perpendicular line and both norms are units. The singles give \(a^2,(1+a)^2\), hence \(a\). Again the frame equation fixes \(vv^*\).

Suppose \(m^2\ne0\). If \(n\) lies on its line, the Gram fixes all means. Otherwise the only competing choice of means is reflection across that line. Align the means instead. Then \(w,z\) are simultaneously reflected. The norm of \(v\) and its squared product with \(m\) permit only reflection or identity up to sign. In axes along and perpendicular to \(m\), if the cross term of \(ww^*+zz^*\) vanishes, both individual cross terms need not vanish. In that case the frame identity alone would be insufficient. Use the singles first.

For each of \(w,z\) with nonzero cross term, preservation of the corresponding squared product requires \(n\perp m\) or \(p\perp m\), respectively. Both are impossible together as \(n+p=-m\). Thus at most one cross term changes. If neither changes, the two directions are axial, on the same axis since \(w\cdot z\ne0\). The simultaneous flip suffices. If exactly one changes, \(vv^*\) must also reflect to maintain the frame identity. Hence the total cross term of the three mean tensors must be zero. As the perpendicular components of \(n,p\) are nonzero opposites, this forces \(m\cdot n=m\cdot p=-m^2/2\), contradicting the necessary orthogonality. This proves uniqueness.

## 2. Two repeated opposite residues and a third opposite pair (sixteen orbits)

Take \(u=(1,1,7,10,16,16)\). Write the vectors
\[
 r+c\pm f,\qquad r-c\pm g,\qquad -2r\pm z ,
\]
in the order of residues \(1,-1,\pm7\). We may swap either repeated pair internally. Exchanging the two pairs together with the last two entries is also allowed. This sends \(c,z\) to their negatives and exchanges \(f,g\).

The invariant block fixes \(r^2\), the Gram of \(c,z\), and \(f^2+g^2\). The two sums within repeated pairs fix \((r\cdot c)^2\) and the last two singles fix \((r\cdot z)^2\). Since \(c^2,z^2,c\cdot z\) are units, the same two-direction argument, including the one-line version, aligns \(r,c,z\) using the permitted joint exchange. Use metric outer products and put
\[
 T=ff^*+gg^*=\tau I-6rr^*-2cc^*-zz^*,\quad
 S=ff^*-gg^*,\quad b=\operatorname{tr}S,\qquad \tau=t/2 .
\]
In a plane
\[
 \det S=-\det T,\qquad \operatorname{tr}(\operatorname{adj}(T)S)=0 .
\]
Expand \(\det(T\pm S)=0\) to see this. Fixing \(S\) determines both outer products and hence both vectors up to permitted swaps.

### Three bins of four labels

For each \(h=-c,c+z,c-z\) the two signs in each of
\[
  |r-h\pm f|^2,\quad |r+h\pm g|^2
\]
form one bin. For \(-c\) these are singles. For \(c\pm z\) they are pair sums up to a common sign. The bins are known by reduction. Put \(\ell=r\cdot h\) and
\[
 A=b/2-2\ell,\quad G=r^*Tr+h^*Th-2r^*Sh,\quad
 F=r^*Sr+h^*Sh-2r^*Th .
\]
The four centered observations are \(A\pm2(r-h)\cdot f,-A\pm2(r+h)\cdot g\). Their mean square, mean cube, mean fourth power are
\[
 V=A^2+2G,\qquad 6AF,\qquad V^2+4A^2 V-4A^4+4F^2 .
\]
The three \(h\)'s satisfy \(2h_0+h_1+h_2=0\). Equality of the three variances therefore gives \(b^2=b'^2\), then equality of \(r^*(bI+2S)h\) for each \(h\).

### Geometric reductions for equal traces

If \(r=0\), use the joint exchange followed by negation to arrange \(b=b'\). For \(b\ne0\), the third moments give \(h^*Sh\) at the three directions. For \(b=0\), the fourth moments give their squares. If \(c,z\) are independent, the three lines are distinct with all mutual products nonzero, by reduction. Three values determine a binary quadratic form. In the squared case, two values agree up to the same sign, which determines a trace-free form up to that sign. Indeed a trace-free form zero on two independent nonorthogonal lines is zero. A common change of sign is the permitted exchange. If \(c,z\) span a line, the single diagonal entry along it and the trace fix both diagonal entries. The determinant fixes the off-diagonal entry up to a reflection in this line, which preserves \(T\). For trace zero one may first choose the common sign.

Now suppose \(r\ne0\) and \(b=b'\). If \(c,z\) are independent, \((S-S')r=0\). A trace-free self-adjoint operator killing a nonisotropic vector in a plane is zero. If \(r\) is isotropic, the difference is a multiple of \(rr^*\). Each \(h\) has unit norm and therefore \(\ell\ne0\). Some \(A\ne0\) by the weighted relation on the three \(h\)'s and independence. The corresponding third moment forces the multiple zero.

For collinear \(c,z\), divide the whole metric and \(\tau\) by \(c^2\), so \(c^2=1\), and write \(z=\lambda c,\ s=r\cdot c,\ R=r^2\). We have \(\lambda\equiv7\bmod17\) and \(h=\alpha c\) with \(\alpha=-1,1+\lambda,1-\lambda\). The three squares of these parameters are distinct. If \(s=0\), reflect across the line of \(r\) and use the joint exchange to arrange equal traces when necessary. For equal traces the variance gives \(r^*(S-S')c=0\). Unless \(s=b=0\), at least two \(A\)'s are nonzero. The third moments give
\(r^*(S-S')r+\alpha^2 c^*(S-S')c=0\) at those two values. This gives equality on a basis if \(r,c\) are independent. If collinear, the trace and determinant finish up to reflection. If \(s=b=0\), the variance fixes the cross term in the orthogonal \(r,c\) axes. The determinant fixes the opposite diagonal entries up to simultaneous negation, achieved by reflection in \(r\) together with the joint exchange.

### The apparent trace reversal

It remains to rule out \(b'=-b\ne0\). Put
\[
 D=(S-S')/(2b),\quad P=(S+S')/2,\quad d(h)=r^*Dr+h^*Dh .
\]
Then \(\operatorname{tr}D=1,\ \operatorname{tr}P=0,\ \operatorname{tr}(PD)=0\). The last identity follows from the equal determinants and traces squared. Both \(P,D\) are orthogonal to \(\operatorname{adj}(T)\) for trace pairing. The variance and third moment give
\[
 r^*Dh=-\ell/2,\qquad r^*Pr+h^*Ph-2r^*Th=4\ell d(h). \tag{1}
\]
For \(\ell\ne0\) the fourth moment gives
\[
 2(r^*Tr+h^*Th-2r^*Ph)-b^2/4-4\ell^2=4d(h)^2 . \tag{2}
\]
Indeed \(F=-2A'd(h), F'=-2A d(h)\) by (1), and \(A^2-A'^2=-4b\ell\). These equations avoid division by an individual centered increment.

### Collinear \(c,z\)

Use the preceding normalization. Here \(s\ne0\). Put \(d_0=r^*Dr,d_1=c^*Dc\) and likewise \(p_0,p_1\) for \(P\). Equations (1)–(2) at the three parameters can be reduced by
\[
 B(a)=(a+1)((a-1)^2-\lambda^2)
 =a^3-a^2-(1+\lambda^2)a+1-\lambda^2.
\]
The quadratic and constant coefficients of the cubic equation, then the linear and constant coefficients of the quartic, give
\[
 p_1=4s d_1,\quad p_0=-(1-\lambda^2)p_1,\quad r^*Pc=-2\lambda^2 d_1^2,
 \quad 2r^*Tr-b^2/4=4d_0^2-4(1-\lambda^2)d_1^2.
\]
First dispose of \(r\) parallel to \(c\). Then \(r=sc\) and (1) gives \(d_1=-1/2\). Hence \(p_1=-2s\ne0\). Comparing \(p_0=s^2 p_1\) with the constant equation gives \(s^2=\lambda^2-1\). Its left side vanishes modulo 17 and its right side reduces to \(-3\).

Now \(r,c\) are independent. The trace identities give \(p_0=2s r^*Pc-Rp_1\) and \(d_0=R(1-d_1)-2s^2\). If \(d_1\ne0\), then \(R+\lambda^2 d_1=1-\lambda^2\). Thus \(d_1\) is a unit, since \(R,s\) vanish modulo 17 and \(\lambda^2\equiv-2\). Now \(d_0\equiv0\). The last displayed equality is impossible modulo 17 because \(r^*Tr,b\) vanish there as well.

If \(d_1=0\), the linear coefficient of the cubic gives \(r^*Tc=-2s d_0\). The trace pairing of \(D\) with \(\operatorname{adj}(T)\) gives \(\tau=12s^2+2+\lambda^2\), using \(r^*Dr=R-2s^2\). Hence \(c^*Tc=6s^2\). But the quadratic coefficient of (2) requires \(2c^*Tc=4s^2\), a contradiction.

### Independent \(c,z\)

Now \(Dr=-r/2\). The eigenvalues of \(D\) are \(-1/2,3/2\), so its eigenlines are orthogonal and nondegenerate. Over the common extension, enlarged if necessary, choose orthonormal axes with \(r=(\rho,0),\ \rho^2=R\ne0\). In these axes
\[
 D=\begin{pmatrix}-1/2&0\\0&3/2\end{pmatrix},\quad
 P=\begin{pmatrix}0&w\\w&0\end{pmatrix},\quad
 T=\begin{pmatrix}a&v\\v&3a\end{pmatrix},\qquad
 wv=0,\quad 3b^2/4+w^2=3a^2-v^2 .
\]
These follow by the trace pairings and determinant. Use reduction in a valuation ring above 17. The trace of \(T\) and \(b\) reduce to zero.

For each \(h=(x,y)\) with \(x\ne0\), the left side of (2) vanishes modulo the maximal ideal. Indeed all terms are products of integral Gram entries, with \(r\), \(f\), \(g\) and their primed counterparts having zero products modulo 17 with every vector used. Consequently \(R+x^2-3y^2\) reduces to zero. Since \(x^2+y^2\) is a unit, we obtain
\[
 x^2\equiv 3h^2/4,\qquad y^2\equiv h^2/4 .
\]
In particular both squares are units. Only the products and squares need to be reduced. For instance \(x^2=\ell^2/R\) and \(y^2=h^2-x^2\) belong to the base field. The constraint on \(d(h)^2\) first ensures that \(R+x^2-3y^2\) has positive valuation. Combining this with \(x^2+y^2=h^2\) justifies reducing the individual squares. No \(x\) can vanish. If \(x(-c)=0\), the other two squared first coordinates would be equal, but their norms reduce in ratio \(8^2:(-6)^2\). If one of those two first coordinates is zero, the other square would equal four times that of \(c\), impossible since neither \(8^2\) nor \((-6)^2\) is 4 modulo 17.

When \(w=0\), equation (1) gives \(a+vy/x=R+x^2-3y^2\). Substitute in (2) and use \(b^2/4=a^2-v^2/3\). This yields
\[
 (1-3y^2/x^2)\big(4x^2(x^2-a)+v^2/3\big)=0.
\]
The second factor is a unit, since \(a\) and \(v^2\) reduce to zero. All three directions would lie on two lines, impossible.

When \(w\ne0\), put \(k=w/\rho\), so \(v=0\). Now (1) gives
\(x^2-3y^2+ky=a-R\). Equation (2) reduces to
\[
 (12a-12R-k^2)(y^2-R/3)=0 .
\]
The last factor is a unit, whence \(k^2=12(a-R)\).
Write \(c=(X,Y), z=(U,V)\). From the off-diagonal entry of \(T\) and the equations for \(-c,c+z,c-z\),
\[
 UV=-2XY,\qquad 2XU-6YV+kV=0,\qquad U^2-3V^2+2kY=0 .
\]
Here \(XY\ne0\). Thus \(kY=6Y^2+U^2\) and \(V^2=U^2+4Y^2\). From the diagonal entries of \(T\) obtain \(a=3R+X^2-3Y^2\). The equation for \(-c\) now gives \(kY=-2R\). Consequently
\[
 U^2=-2(R+3Y^2),\quad V^2=-2(R+Y^2),\quad
 X^2=(R-3Y^2)^2/(3Y^2).
\]
Indeed \(kY=-2R\) and \(k^2=12(a-R)\) give \(a=R+R^2/(3Y^2)\). Equating with \(3R+X^2-3Y^2\) gives the displayed expression for \(X^2\). Squaring \(UV=-2XY\) now gives
\[
 0=U^2V^2-4X^2Y^2
   =4(R+3Y^2)(R+Y^2)-\tfrac43(R-3Y^2)^2
   =\tfrac83 R(R+9Y^2).
\]
Here \(R\equiv0\) and \(Y^2\equiv c^2/4\not\equiv0\) modulo 17 by the argument at \(h=-c\). Thus \(R+9Y^2\) is a unit. The product forces \(R=0\), contradicting nondegeneracy of the eigenline of \(r\). This last use of the reduction is essential.
