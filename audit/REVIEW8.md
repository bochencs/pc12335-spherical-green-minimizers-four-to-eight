# Independent check of the eight-point lower bound

Checked against the official PC-12335 problem statement. The [eight-point certificate](../certificates/certificate8.json.gz) has SHA-256 `f58595c24de26ff1f5866924f3ae2d0cbacfeabb8d7ce56b7a772b6527b661c6`. I obtained a zero coefficient difference on all 501 permutation orbits. All 27 matrices passed a strict positivity check with 350 positive leading minors of explicit lower bounds. The calculation used exact integers. It gives a computer-assisted proof without a theorem prover.

I compared the proof of (8) in [the main draft](../PROOF.md) and the [Python verification code](../scripts/verify8.py) against this argument. I found no mathematical discrepancy.

Together with [the earlier checks](REVIEW.md), this proves every case in PC-12335. The [classification of equality](../EIGHT.md) also confirms balance (zero center of mass) for all minimizers through eight points. The [Hessian proof](../HESSIAN8.md) is separate, since the certificate uses stationarity equations that need not hold along an arbitrary curve through a minimum.

## Running the checks

From the repository root, run the exact pure-Python verifiers:

~~~sh
python3 -I -B -W error scripts/verify8.py
python3 -I -B -W error scripts/equality8.py
python3 -I -B -W error scripts/hessian8.py
~~~

In addition to the pure-Python verifier `scripts/verify8.py`, an independent C++17+GMP reimplementation checked all 27 positive matrices (350 positive pivots), 225 determinant terms, 47 stationary terms, and all 501 permutation orbits with zero residual. Compare the printed digest with the one above. The [recorded output](check8.txt) includes the full block orders. The orbit calculation alone can be run with `bash run8.sh` without specifying a file. A test input with all 27 Gram weights replaced by identity matrices and all auxiliary terms removed failed the coefficient check, as intended.

## Polynomial identity

Write \(G=(g_{ij})=(w_i\cdot w_j)\), \(g_{ii}=1\). Put \(K=2^8 e^{-8}B_2\). Polarizing the spherical moments gives
\[
 K=\sum_{F\ \text{matching}}\prod_{ij\in F}g_{ij}/(2|F|+1)!!.
\]
The program recurses on all 764 matchings, including the empty one. This formula holds also when labels give coincident points, by continuous extension. Put \(t=t_*\) and \(f(t)=(1-t)^4/128+t(1+t)^2/280\).

Write \(\mathcal S\) for averaging over the eight labels. Use the seeds and the matrices \(A\) in (3) of [the seven-point proof](../PC12337/PROOF.md), replacing 7 by 8 and the maximum Gram degree by 8. The scalar seed length for tensor order \(k\in\{0,1,2\}\) is \(\lfloor(8-k)/2\rfloor\). Code zero denotes a unit factor, and positive codes enumerate off-diagonal pairs in lexicographic order starting at one. Each seed ends with its \(k\) tensor marks. With \(D\) the positive denominator in the file, the identity checked has the form
\[
 D(9K-256f(t)) =
 \sum_{\rm blocks} \frac{1}{s}\operatorname{tr}(U Q U^\top A)
 +\sum_{225\ \rm records}\gamma\mathcal S(g_E\det G_{I,J})
 +\sum_{47\ \rm records}\delta\mathcal S(g_E T_{ab}),
\]
where \(g_E\) is the product of the extra edge factors of a record. Each determinant uses \(I=\{0,1,2,3\}\) and \(J=\{4-h,5-h,6-h,7-h\}\) for its recorded overlap \(h\). Every minor vanishes by rank at most three. The last terms use
\[
 T_{ab}= 945\left[(w_a\cdot\nabla_{w_0} K)g_{0b}
                        -(w_b\cdot\nabla_{w_0} K)g_{0a}\right].
\]
The gradient is taken from the multilinear extension before imposing the unit constraints. At a constrained global minimum each point gradient is parallel to its point. Thus \(T_{ab}\) vanishes in every labeling. This argument includes repetitions and \(a=0\). The checker chooses the partner \(i\ne0\) for label zero and enumerates all 76 matchings \(F\) of the other six labels. Their contributions before the extra factors are
\[
 \frac{945}{(2|F|+3)!!}\,g_F\,(g_{ai}g_{0b}-g_{bi}g_{0a}).
\]
No stationarity equation is imposed on an arbitrary test configuration.

By compactness a minimizer exists. At that minimizer every block contributes nonnegatively because \(A\) is a positive multiple of an averaged Gram matrix, \(s>0\), and \(Q\) is positive definite. Hence \(9K\ge256f(t)\) there and everywhere. The square antiprism attains equality by the azimuthal calculation in [EIGHT.md](../EIGHT.md). Thus \(\min B_2=e^8f(t)/9\).

## Independent expansion

The code uses \(X=35t\) and the monic relation \(X^3=93X^2-4235X+37975\). A file triple \((a,b,c)\) represents \(a+bX+c(X^2-93X)/35\). The checker works with its multiple by 35 in the power basis. The three factors \(U,Q,U^\top\) therefore give a scale \(35^3\). The other terms receive the same scale. The offset is constructed independently from
\[
                   35^4\,256 f(t)=2(35-X)^4+32X(35+X)^2.
\]
Another factor \((8!)^2\) clears all remaining denominators, with the block divisions checked exactly.

For row and column permutation groups \(R,C\), let \(L_v\) be the sum over distinct row images of a seed. Write \(Y_v=\sum_{c\in C}\operatorname{sgn}(c)cL_v\). By permutation invariance,
\[
 \frac{|R|}{|C|}\mathcal S\langle Y_u,Y_v\rangle
               =|R|\mathcal S\langle L_u,Y_v\rangle .
\]
The checker enumerates the distinct row images on the left of the pairing and signed column images on the right. Both lists are expanded explicitly. The scalar pairing multiplies the Gram factors. The order-one pairing adds a marked edge. The order-two pairing uses \(3g_{il}g_{jh}+3g_{ih}g_{jl}-2g_{ij}g_{lh}\), as in [the earlier review](REVIEW.md). Off-diagonal block entries count twice.

All products have degree at most eight. If \(d_i\) is the incidence count at label \(i\), they satisfy \(\sum_i(d_i-2)_+\le2\). For each seed the checker verifies excess at most one over incidence one, including tensor marks. Pairing two seeds gives the claimed bound. Minor records are checked with their row and column incidences added. A stationary record has excess at most two over incidence one after adding labels \(a,b\). Each matching-gradient term then adds at most one further incidence to every label. Removing diagonal factors only decreases incidence.

In particular every edge multiplicity is at most three. A fourth copy would already give excess four. Hence the two bits allocated per edge suffice, and multiplication corresponds to addition without bit carries. The program generates all admissible products and takes connected components under adjacent label transpositions. It finds 4,839,566 labeled products, with orbit counts by degree \(1,1,3,8,21,47,102,161,157\). Adding coefficients within each orbit gives precisely the coefficients in the basis of permutation averages. Every coefficient difference vanishes in all three power-basis coordinates.

The key table checks exact key equality after hashing. Counts fit signed 64-bit integers. A row list has at most 40,320 terms and the sum of absolute multiplicities on the other side is at most one million, both checked. The sum of absolute tensor coefficients is at most eight. Large field coefficients and matrix entries use GMP integers.

## Strict positivity

The cubic in \(t\) is strictly increasing. For \(P=2^{192}\), the checker finds \(m\) with \(11<m/P<X<(m+1)/P<12\) by evaluating the monic cubic with exact opposite signs. For each scaled matrix entry \(a+bX+cX^2\) form
\[
 L=P^2 a+Pmb+m^2c.
\]
The error relative to \(P^2(a+bX+cX^2)\) is at most \(P(|b|+24|c|)\). Let \(H\) be the maximum of these bounds in the matrix. Choose a nonnegative shift \(j\) so that the largest \(|L|/2^j\) has at most 168 integer bits. Taking the integer floor of every \(L/2^j\) incurs total entrywise error at most \(\lfloor H/2^j\rfloor+2\), including the root enclosure. Subtract the matrix order times this error bound from the diagonal. The resulting integer matrix is a lower bound in quadratic-form order by the absolute row sum estimate. Its leading principal minors are positive by Bareiss elimination with exact divisibility checks. This proves strict positivity at the specified real root, with no reliance on a floating-point eigensolver.
