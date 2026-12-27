# Equality and Hessian kernels at exponent two, four through seven points

Under the exact certificate identities for five, six and seven points, all global minimizers at these sizes are the stated bipyramids up to relabeling and rotation. They are balanced. The Hessian kernel dimensions at sizes four through seven are respectively 3, 3, 3 and 5. Thus in the last case there are precisely two additional independent directions modulo rotations. These results apply to PC-12335 (and the seven-point case in PC-12337) at the stated sizes and exponent only.

The four-point equality case already appears in the records of PC-12335 issue 7351. PC-12337 issue 7354 records the extra two seven-point directions conditional on global minimality. We give the arguments needed here.

## Common notation

Write \(K=2^N e^{-N} B_2\), \(S=\sum_iw_i\), \(M=\sum_iw_iw_i^\top\), \(g_{ij}=w_i^\top w_j\), \(s_i=w_i^\top M w_i\). Let \(m_r\) denote the matching polynomial of size \(r\), with each unordered matching counted once. For \(N\le7\) spherical moments give
\[
                    K=1+m_1/3+m_2/15+m_3/105.
\]
If \(t=\|S\|^2\), then
\[
 m_1=(t-N)/2,\qquad
 2m_2=m_1^2+(\operatorname{tr}M^2-N)/2
                    -N+2t-S^\top M S.                                  \tag{1}
\]
Indeed \(2m_2=m_1^2+\sum_{i<j}g_{ij}^2-\sum_i(\sum_{j\ne i}g_{ij})^2\). The last sum is the sum of squares of \(w_i^\top S-1\). The same identity applies to any remaining set of points after deleting labels.

The [direct certificate check](audit/REVIEW.md) gives \(15K\ge4\) at five, \(21K\ge4\) at six and \(7K\ge1\) at seven points. At five, the triangular bipyramid has \(S=0\), \(\operatorname{spec}M=(2,3/2,3/2)\). Substitution in (1) gives equality. The other two equality examples follow below and in [EQUALITY.md](EQUALITY.md).

We use only the one-row blocks. Denote the traceless part of a matrix by \(A^\circ=A-\operatorname{tr}(A)I/3\). Each column of \(U\) gives a linear combination of orbit sums that vanishes at equality by positive definiteness. This holds also to first order along any Hessian null vector. Indeed the excess over the minimum is a sum of positive quadratic forms in the tensor coordinates with fixed positive weights. The minor terms vanish identically on the domain. Differentiating twice at equality gives a sum of positive quadratic forms on the first derivatives, each multiplied by two. All first derivatives must therefore vanish on a null vector. In particular, linear combinations or smooth multiples of these equations may be differentiated there. Columns below use zero-based indices. The exact matrix products are checked by [equality.py](scripts/equality.py).

## Four points

By (1),
\[
 30(K-16/45)=5t+t^2/4+\tfrac12\|M-4I/3\|_F^2-S^\top M S.
\]
As \(M\le4I\), equality requires \(S=0\) and \(M=4I/3\). Writing \(W\) for the matrix with columns \(w_i\), we get \(W^\top W=(4/3)(I-\mathbf1\mathbf1^\top/4)\). This is the regular tetrahedron and gives equality. The Hessian lower bound forces \(\dot S=0\) and \(\dot M=0\) on the kernel. Since \(\ker W=\langle\mathbf1\rangle\), we can write \(\dot W=AW\). Now \(0=\dot M=(4/3)(A+A^\top)\), so only simultaneous rotations occur.

## Five points

At tensor order one, columns 9 and 6 give the sums for seeds \((0,0,0)\) and \((1,1,0)\). These are \(S\) and \(\sum_i(s_i-1)w_i\). At tensor order two, column 0 minus column 3 has coefficients \((-1,-1,2,2)\) on
\[
                (0,0,0),\ (0,0,1),\ (1,0,0),\ (1,0,1)
\]
and zero elsewhere. Before taking traceless parts and the common factor \(\sqrt6\), their respective sums are
\[
 M,\qquad (SS^\top-M)/2,\qquad
 \sum_i(w_i^\top S-1)w_iw_i^\top,\qquad(M^2-M)/2 .
\]
The resulting equations are
\[
          S=0,\qquad \sum_i s_iw_i=0,\qquad (M^2-7M/2)^\circ=0.       \tag{2}
\]
In particular the first equation justifies dropping terms containing \(S\) in the other two.

The scalar possibility \(M=(5/3)I\) is impossible. In that case \(I-(3/5)W^\top W-\mathbf1\mathbf1^\top/5\) is a rank-one projection with all diagonal entries \(1/5\). Its unit spanning vector has entries \(\pm1/\sqrt5\) and is perpendicular to \(\mathbf1\), impossible for odd length. Thus \(M\) has two distinct eigenvalues, a simple value and a double value. Their sum is \(7/2\) by (2) and their sum with multiplicity is 5. They are respectively \(2\) and \(3/2\).

Let \(z_i\) be the coordinate of \(w_i\) on the simple axis. Then \(s_i=3/2+z_i^2/2\) and \(\sum_i z_i^2=2\). Put \(q_i=z_i^2-2/5\). The vector \(q\) is nonzero, because five numbers of common nonzero magnitude cannot sum to zero. Equation (2) implies \(q\in\ker W\), and \(q\perp\mathbf1\). Since \(M\) is invertible, the rank-two projector onto \(\ker W\) has two descriptions
\[
 I-W^\top M^{-1}W=\mathbf1\mathbf1^\top/5+q q^\top/\|q\|^2.
\]
Equating diagonals gives
\[
             (z_i^2-2/5)^2/\|q\|^2=2/15+z_i^2/6.
\]
The squared coordinates consequently take exactly two values. The two groups each sum to zero by \(S=0\) and \(Wq=0\). Neither group can be a singleton. They are an antipodal pair and a balanced triple, necessarily equilateral. If the pair is \(\pm v\), then \(v^\top M v\le2\) forces all three remaining points perpendicular to \(v\). This proves uniqueness.

## Six points

At tensor order one, column 2 selects seed \((0,0)\). At order two, column 6 selects \((0,0,0)\). Thus at equality
\[
                            S=0,\qquad M=2I.                       \tag{3}
\]
For any balanced configuration satisfying (3), (1) gives \(m_1=-3\) and \(m_2=3\). Fix a pair \(i,j\), and put \(g=g_{ij}\). For the remaining four points the first matching sum is \(-1+g\) and the sum of squared edge weights is \(1+g^2\), since \(\sum_{l\ne i}g_{il}^2=1\) and the total squared edge weight is 3. With \(v=w_i+w_j\), their sum of squared off-diagonal row sums is
\[
  \sum_{l\ne i,j}(1+w_l^\top v)^2
       =4-2\|v\|^2+v^\top(2I-w_iw_i^\top-w_jw_j^\top)v
       =4-2(1+g)^2.
\]
Hence their second matching sum is \(g+2g^2\). Matching any fixed \(i\) first gives
\[
               m_3=1+2\sum_{j\ne i}g_{ij}^3\ge-1
\]
since \(g^3\ge-g^2\) on \([-1,1]\). The octahedron achieves equality and gives \(K=4/21\). For any minimizer equality is required for every \(i\). Thus each off-diagonal entry is 0 or \(-1\), with one \(-1\) per row. The points form three mutually orthogonal antipodal pairs.

## Hessian kernel at five and seven points

Take the bipyramids and write \(m=N-2\), \(a=m/2\), \(n_i=(\cos\theta_i,\sin\theta_i)\), \(\theta_i=2\pi i/m\). Write \(J\) for a quarter turn in the equatorial plane. Denote pole velocities at \(\pm e_3\) by planar vectors \(p_+,p_-\), and equatorial velocities by \(\alpha_iJn_i+b_i e_3\). We analyze a Hessian null vector. Simultaneous rotations lie in the kernel at any minimum. Since \(M=\operatorname{diag}(a,a,2)\) and \(a\ne2\), subtracting a simultaneous rotation can set the axial-planar block of \(\dot M\) to zero. Indeed the change from an infinitesimal skew matrix \(A\) is \(AM-MA\), with that block multiplied by the nonzero eigenvalue difference. The axial diagonal derivative already vanishes by tangency. The planar block \(H\) of \(\dot M\) is traceless, since \(\operatorname{tr}M=N\) throughout.

At five points differentiation of the last equation of (2) now gives \((2a-7/2)H=0\), hence \(H=0\).

At seven, [EQUALITY.md](EQUALITY.md) gives \(S=0\) and
\[
                 \sum_i s_i w_iw_i^\top=M^2.                       \tag{4}
\]
Both follow from one-row block equations even to first order, since the trace identity in the proof of (4) holds for every configuration. As at five points, order-one column 6 selects \((1,1,0)\), giving \(\sum_i s_iw_i=0\) using balance. For the planar block of (4), each equatorial \(\dot s_i=n_i^\top H n_i\) by tangency, giving
\[
                    a H=\sum_i(n_i^\top H n_i)n_i n_i^\top.
\]
For traceless planar \(H\), the sum on the right equals \(5H/4\). Expand \(n_i^\top H n_i=H_{11}\cos(2\theta_i)+H_{12}\sin(2\theta_i)\) and sum over the fifth roots of unity. As \(a=5/2\), again \(H=0\).

Thus in both cases \(\dot M=0\) and \(\dot s_i=0\) for every point. Differentiating \(S=0\) and \(\sum_i s_iw_i=0\), the distinct eigenvalues give
\[
 p_++p_-=0,\qquad \sum_i b_i=0,\qquad \sum_i\alpha_i J n_i=0.
\]
For the triangle the last condition makes \(\alpha_i\) constant. For the pentagon use also the two equations \(H=0\), equivalent to \(\sum_i \alpha_i e^{2\mathrm i\theta_i}=0\) by differentiating the planar second moment. The degree-one and degree-two Fourier coefficients both vanish, so again \(\alpha_i\) is constant. Remove the common axial rotation.

At seven, the off-diagonal block of \(\dot M=0\) and that of differentiated (4) give
\[
 p_+-p_-+\sum_i b_i n_i=0,\qquad
 2(p_+-p_-)+a\sum_i b_i n_i=0.
\]
Thus both pole velocities vanish and \(b_i\) has only frequency two. These two directions do lie in the kernel, as shown independently in the [angular calculation](audit/REVIEW.md). This proves exact nullity five.

At five, \(p_+-p_-=-\sum_i b_i n_i\), so
\[
 \|p_+\|^2+\|p_-\|^2=\tfrac12\left\|\sum_i b_i n_i\right\|^2
                         =\tfrac34\sum_i b_i^2,
\]
using \(\sum b_i=0\) and the equilateral Gram matrix. In (1) all terms containing \(S\) have zero second derivative when \(S=\dot S=0\). Since \(\dot M=0\) and \(m_3\equiv0\), along the proposed null direction we obtain
\[
 K''=\operatorname{tr}(M\ddot M)/30
     =\frac1{30}\left(\sum_i b_i^2-\|p_+\|^2-\|p_-\|^2\right)
     =\frac1{120}\sum_i b_i^2.
\]
The middle equality uses \(M=(3/2)I+e_3e_3^\top/2\) and the unit-sphere acceleration constraint. Hence all these velocities vanish. This proves exact nullity three.

## Hessian kernel at six points

Write the velocities at \(\pm e_i\) as \(p_i\pm d_i\) with \(p_i,d_i\perp e_i\). Differentiating (3) gives \(\sum_i p_i=0\), and the matrix with columns \(d_i\) is skew-symmetric. Remove that simultaneous rotation. Along a curve with the remaining velocities we have \(S=\dot S=\dot M=0\) at the initial point. In (1), \(m_1''=m_2''=0\) since \(\operatorname{tr}(M\ddot M)=2\operatorname{tr}\ddot M=0\).

Use a curve parameter \(h\). Each opposite edge has inner product \(-1+2h^2\|p_i\|^2+O(h^3)\) along a smooth curve. In \(m_3\) the matching of three opposite edges contributes \(2\sum_i\|p_i\|^2\) to the quadratic coefficient. For each pair of axes \(i,j\), the two cross matchings with one opposite edge on the remaining axis contribute
\[
                2[(p_i\cdot e_j)^2+(p_j\cdot e_i)^2].
\]
Indeed each cross edge between signs \(\epsilon,\delta\) has linear coefficient \(\epsilon e_i\cdot p_j+\delta e_j\cdot p_i\). Its complementary cross edge has the negative coefficient and the remaining opposite edge starts at \(-1\). Matchings with no opposite edges contribute only at order three or higher. Summing gives \(K''=8\sum_i\|p_i\|^2/105\). A null direction therefore has no remaining velocity. This proves exact nullity three.

No assertion for other exponents or all higher sizes follows from these finite results. 
