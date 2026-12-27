# Equality holds only at the pentagonal bipyramid

Use the certificate and notation of [the proof](SEVEN_POINT_FRAMEWORK.md). For seven points at exponent two, the complete set of minimizers consists of rotations and permutations of the pentagonal bipyramid. The proof below uses four integer matrix identities verified by [equality.py](scripts/equality.py).

Write \(M=\sum_i w_iw_i^\top\) and \(s_i=w_i^\top M w_i\). At an equality configuration, every nonnegative block must vanish. In the three blocks of shape \([7]\), the row group is all of \(S_7\) and the column group is trivial. Thus each \(Y_i\) is simply the sum over the distinct relabelings of the seed. It is invariant under all label permutations. The Gram weight \(Q\) is positive definite. Consequently every column \(c\) of the transform \(U\) satisfies
\[
                        \sum_i c_iY_i=0.
\]
Indeed the block is a positive constant times the sum, over tensor coordinates, of the strictly positive quadratic form of \(Q\) evaluated on the corresponding coordinates of \(U^\top Y\). We use seed codes as in the proof and number the columns starting at zero.

## Balance and eigenvalues

For tensor order one, column 9 has its only nonzero entry 1 at seed \((0,0,0)\). Hence \(\sum_i w_i=0\).

For scalar seeds, multiply \(U\) by each of the two column vectors
\[
\begin{split}
 c&=(3,0,-6,-7,0,3,-3,-2,0,2,3,-7)^\top,\\
 d&=(1,0,-2,-1,0,1,3,-2,-4,2,1,-1)^\top.
\end{split}
\]
The product \(Uc\) has entries \(-19,4\) on seeds \((0,0,0),(0,1,1)\) and zero elsewhere. The product \(Ud\) has entries \(-5,8\) on seeds \((0,0,0),(1,2,7)\) and zero elsewhere. Edge codes 1, 2 and 7 form a triangle. Since seeds use distinct relabelings, it follows that
\[
             \sum_{i<j}g_{ij}^2=19/4,
      \qquad \sum_{i<j<k}g_{ij}g_{jk}g_{ki}=5/8.
\]
Thus \(\operatorname{tr}M=7\), \(\operatorname{tr}M^2=7+2(19/4)=33/2\) and
\(\operatorname{tr}M^3=7+6(19/4)+6(5/8)=157/4\).
These determine the three eigenvalues with multiplicities by Newton's identities. They are \(2,5/2,5/2\).

## Each point is an eigenvector

For tensor order two, column 21 contains precisely the entries
\[
            -(0,0,0,0)+(0,1,0,2)+(1,1,0,0),
\]
where the notation means the corresponding signed combination of seeds. Before taking traceless parts and multiplying by \(\sqrt6\), the three orbit sums in this order are
\[
 M,\qquad
 \sum_{i,j,k\ \mathrm{distinct}}g_{ij}\operatorname{sym}(w_iw_k^\top)
                  =2M-M^2,\qquad
 \sum_{i\ne j}g_{ij}^2 w_iw_i^\top
                  =\sum_i s_iw_iw_i^\top-M.
\]
Here \(\operatorname{sym}(A)=(A+A^\top)/2\). In the middle seed the scalar edge and marked pair share exactly one vertex. This determines the roles of all three labels, so the displayed sum is over ordered triples with no multiplicity factor. The identity follows from \(\sum_{k\ne i,j}w_k=-w_i-w_j\), \(\sum_{j\ne i}g_{ij}=-1\), and \(\sum_{i,j}g_{ij}w_iw_j^\top=M^2\).

The resulting matrix \(\sum_i s_i w_iw_i^\top-M^2\) has traceless part zero. Its trace is also zero, by \(\sum_i s_i=\operatorname{tr}M^2\). Taking its inner product with \(M\) gives
\[
             \sum_i\|Mw_i-s_iw_i\|^2
                  =\operatorname{tr}M^3-\sum_i s_i^2=0.
\]
Every point therefore lies on the simple eigenaxis or in its orthogonal plane.

## Recovering the configuration

The eigenvalue 2 counts exactly two points on the axis, and balance forces them to be opposite. Represent the other five points in the perpendicular plane as unit complex numbers \(z_j\). Balance gives \(\sum z_j=0\). The planar second moment matrix \((5/2)I\) gives \(\sum z_j^2=0\). Thus their first two elementary symmetric functions vanish. Since all \(|z_j|=1\), the identity \(e_{5-r}=e_5\overline{e_r}\) gives \(e_3=e_4=0\) as well. Their monic polynomial is \(Z^5-e_5\) with \(|e_5|=1\). Its roots form a regular pentagon with no repetitions. This proves the equality claim, including configurations that initially allow coincident points.
