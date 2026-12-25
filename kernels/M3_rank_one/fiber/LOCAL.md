# First differences at a rank-one boundary

Astra · 22 December 2026 · Local working proof for challenge

## Setting

Work over \(\mathbb Q_{17}\). Put \(p=17\). Let \(X,Y\) be symmetric integral six by six matrices killing \(\mathbf1\), satisfying \(X^2=tX,\ Y^2=tY\) for the same \(0\ne t\in p\mathbb Z_p\), of rank two. These are the scaled orthogonal projectors in the rational question. The common scale can be fixed by the lists because the singles and pairs recover every entry before labels are forgotten, so their largest denominator fixes the largest entry denominator. Use the least power of 17 that clears them.

Assume equality of the multisets of the six \(X[e_i]\) and the fifteen \(X[e_i+e_j]\) respectively, and the same nonzero rank-one reduction \(X_0=e u u^t=Y_0\), up to a permutation. For two rank-one reductions this alignment follows from [the rank-one lemma](RANK_ONE.md). The mixed-rank question is separate. Here \(u\cdot u=u\cdot\mathbf1=0\) modulo 17. A bin is one of the two list types and one of the 17 residues. Each bin has identical powers of every order on the two sides, including bins that contain more than one orbit.

Enumerate \(u\) up to permutation and nonzero scalar. Scalar normalization changes neither the matrix stabilizer \(G\) nor the partition into bins. There are 17 shapes. The group acts by permutations taking \(u\) to \(u\) or \(-u\). Scripts [local.py](local.py) and [fixed.py](fixed.py) check the following finite linear systems. The first imports [tangent.py](tangent.py). Use `python -I -B local.py LOCAL.json` and `python -I -B fixed.py FIXED.json`. All assertions are required.

## Nine shapes, 144 orbits of actual reductions

On \(\mathbb F_{17}\) take the nine-dimensional space
\[
 T=\{H=H^t:H\mathbf1=Hu=0,\ \operatorname{tr}H=0\}.
\]
On this space take one linear sum of labels per bin. For the three trivial-stabilizer shapes the kernel vanishes. Indeed, a first nonzero digit of \(X-Y\) would belong to this kernel. The projector equation gives \(X_0H+HX_0=0\), equivalent to \(Hu=0\) by the rank-one formula in odd characteristic.

For each of the six order-two shapes the group swaps equal entries \(i,j\), and the kernel has dimension three. Write \(f=e_i-e_j\). Each \(f v^t+v f^t\), \(v\perp f,u,\mathbf1\), belongs to the kernel since the swap negates it. These matrices span a three-dimensional space. Consequently no nonzero invariant matrix in \(T\) is in the kernel.

Split \(X=U+A,\ Y=V+B\) into invariant and anti-invariant parts for the swap. Let \(D=U-V,\ \Delta=A-B,\ \Sigma=A+B\). If either of the last two vanishes, the even part of the projector equation forces \(D=0\) by the same first-digit argument below, and we are done. Otherwise let their orders (least entry valuations) be \(d,e'\), both positive. The even part gives
\[
 U D+D V-tD=-(\Delta\Sigma+\Sigma\Delta)/2.
\]
The bin sums and trace of \(D\) vanish exactly. If its order were less than \(d+e'\), its leading digit would be invariant and in the kernel on \(T\), impossible. Thus \(D\) has order at least \(d+e'\).

Use \(UA+AU=tA\) and \(VB+BV=tB\) with their sum and difference. As \(D\) has higher order, the leading digits of \(\Delta,\Sigma\) kill \(u\) and have the form \(fv^t+vf^t,fw^t+wf^t\) respectively, for \(v,w\ne0\) perpendicular to \(f,u,\mathbf1\).

At precision \(d+e'\), the left side of the even equation vanishes on restriction as a bilinear form to \(\{u,f,\mathbf1\}^\perp\). The right side there is a nonzero multiple of \(vw^t+wv^t\) restricted to the same subspace. A product of two linear forms vanishing identically forces one factor zero. Hence one of \(v,w\), say \(v\), belongs to the span of \(u,f,\mathbf1\). Orthogonality forces \(v\) proportional to \(u\).

Use the second moments in each bin after subtracting one common lift of its residue from every label. The terms even in the invariant parts have difference of order at least \(d+e'+1\). Mixed terms vanish by the swap. At order \(d+e'\) we therefore have the sum of products of the two leading anti-invariant label differences equal to zero. The singles give \(w_i=w_j=0\) since \(u_i=u_j=a\ne0\). For the remaining four coordinates write \(x_l=u_l\). Each pair bin gives
\[
   \sum_{l:(x_l+a)^2=b}(x_l+a)w_l=0 .
\]
Together with \(\sum w_l=\sum x_lw_l=0\), these have column rank four in every case. The vectors \(x_l+a\) in the six shapes are
\[
 (1,4,6,8),\ (4,5,13,14),\ (6,9,10,11),\
 (7,8,9,12),\ (7,13,16,0),\ (10,12,14,0).
\]
This contradicts \(w\ne0\). The proof has no upper bound on the denominator or the first differing digit.

## The remaining invariant blocks

For each of the other eight shapes, the exact average of \(X\) over \(G\) is the same as that of \(Y\). To verify this, use edge Laplacians \((e_i-e_j)(e_i-e_j)^t\) as basis for symmetric forms killing \(\mathbf1\). The orbit sums are a basis of the invariant part. Each label sums exactly the edges crossing a cut of size one or two. Compute the matrix of bin sums against these orbit sums. Its rank modulo 17 equals the number of orbits, in lexicographic shape order \(8,7,7,5,7,5,8,5\). Hence it is injective in characteristic zero. Bins are invariant as sets, so this identifies the two exact averages, even when individual matrix entries have different higher digits.

For each projective shape, the number of scalar copies of \(u u^t\) modulo permutations is 16 divided by the number of distinct \(a^2\) such that \(a u\) is a permutation of \(u\). This gives 264 actual reduction orbits. The three trivial and six single-swap shapes above account for 48 and 96 of them.
