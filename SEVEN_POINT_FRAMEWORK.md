# Supporting Polynomial Certificate Framework (Equations 1–6, Seven-Point Setup)

This supporting module records the exact invariant polynomial sum-of-squares framework (equations (1)–(6)) underlying the five-, six-, seven-, and eight-point certificates in `PROOF.md`, originally developed for the seven-point case (also referenced in accepted [Physics Commons #10011](https://github.com/OpenRSI-Foundation/physics-commons/issues/10011) for PC-12337).

The new step is an exact sum-of-squares certificate for the global minimum. JIANG HAN in [Physics Commons #7354](https://github.com/OpenRSI-Foundation/physics-commons/issues/7354) identified the two null directions conditional on global optimality. Section 3 below gives a direct computation of those directions. org/abs/2309.04320). Here we work with the exponential Green integral in [Problem 6.5.2](https://arxiv.org/abs/2610.15004).

## 1. A polynomial in the Gram matrix

Let \(w_0,\ldots,w_6\) be unit vectors in \(\mathbb R^3\), with repetitions allowed. Set \(g_{ij}=w_i\cdot w_j\). For the spherical probability area measure, write
\[
 K(W)=\int_{S^2}\prod_{i=0}^6(1-x\cdot w_i)\,d\sigma(x).
\]
Since \(|x-w|^2=2(1-x\cdot w)\), the energy in the question is \(B_2=e^7 K/128\).

Let \(M_k\) be the sum of \(\prod_{ij\in D}g_{ij}\) over all matchings \(D\) of \(k\) disjoint edges on the seven labels. Spherical moments give
\[
 K=1+M_1/3+M_2/15+M_3/105.                                      \tag{1}
\]
Indeed the odd moments vanish by reflection. The \(2k\)-linear moment is the sum over pairings divided by \((2k+1)!!\). This follows by polarization from \(\int (x\cdot v)^{2k}\,d\sigma=|v|^{2k}/(2k+1)\).

Write \(\mathcal S\) for averaging a polynomial over the \(7!\) permutations of the labels. The numbers of matchings are \(21,105,105\) respectively. Thus the target polynomial is
\[
 F=7K-1=6+49\mathcal S(g_{01})+49\mathcal S(g_{01}g_{23})
                  +7\mathcal S(g_{01}g_{23}g_{45}).                 \tag{2}
\]

## 2. Certificate that \(F\ge0\)

The finite certificate consists of [certificate.json.gz](certificate.json.gz) and the integer verifier [verify.py](verify.py). The proof uses no accuracy assumption on an optimization routine. We specify the polynomial identity, the exact checks and their relation to the data.

### Positive blocks

A seed \(u\) is a scalar monomial \(m\) in the entries of \(g\) together with \(k\) marked vertices. Its value \(T_u\) is one of
\[
 \begin{array}{ll}
  k=0 &m,\\
  k=1 &m w_i,\\
  k=2 &m\sqrt6\,\big[(w_iw_j^\top+w_jw_i^\top)/2-g_{ij}I/3\big].
 \end{array}
\]
Use the ordinary real inner product, including the Frobenius product on matrices. For marks \((i,j),(l,h)\) in the last case, the inner product after removing the two monomials is
\[
              3g_{il}g_{jh}+3g_{ih}g_{jl}-2g_{ij}g_{lh}.
\]
Consequently all entries below are polynomials in \(g\).

For each block, write the labels \(0,\ldots,6\) into successive rows of the specified lengths. Let \(R,C\) be the permutation subgroups preserving each row, respectively each column, as a set. Let \(O_i\) be the **distinct** seeds in the \(R\)-orbit of seed \(u_i\). Define
\[
 Y_i=\sum_{\pi\in C}\operatorname{sgn}(\pi)\sum_{u\in O_i}T_{\pi u},
 \qquad
 A_{ij}=\frac{|R|}{|C|}\,\mathcal S\langle Y_i,Y_j\rangle .        \tag{3}
\]
Thus \(A\) is positive semidefinite at every configuration because each summand in its permutation average is a Gram matrix. The signed sum within \(Y_i\) causes no sign restriction on this fact.

For an integer matrix \(U\) and a positive definite integer matrix \(Q\), each block contributes
\[
                  \frac1s\sum_{i,j}(U Q U^\top)_{ij} A_{ij},       \tag{4}
\]
where \(s\) is a positive integer. The expression is nonnegative by the trace product of two positive semidefinite matrices.

### Polynomial identity and data format

Each entry of the list called blocks supplies, in order, \(k\), row lengths, seeds, \(s\), \(U\), and the upper triangle of \(Q\) in row order. The common integer denominator is \(D>0\). Each seed starts with \(\lfloor (6-k)/2\rfloor\) scalar factor codes. Code zero means one. Codes 1 through 21 index the unordered pairs of distinct vertices in lexicographic order. The remaining \(k\) entries are the marked labels. Products and the two marks are unordered within their respective lists.

Each entry of the list called minors gives an overlap \(a\), two scalar factor codes defining a monomial \(m_a\), and a signed coefficient \(c_a\). The associated row indices are \(I=(0,1,2,3)\), and the columns are \(J_a=(4-a,5-a,6-a,7-a)\). In the following sum each record contributes separately, also when overlaps repeat. The exact identity checked by the verifier is
\[
 D F
   = \sum_{\text{33 blocks}}\frac1s\sum_{i,j}(U Q U^\top)_{ij} A_{ij}
      +\sum_{\text{49 records}}c_a\,\mathcal S\big(m_a\det g_{I,J_a}\big).
                                                                         \tag{5}
\]
For unit vectors \(g_{ii}=1\). Every \(4\)-row minor vanishes because \(\operatorname{rank}g\le3\). Equation (5) therefore proves \(K\ge1/7\) globally.

### Exact verification of (5)

The verifier uses the following expansion to avoid full pairwise products of orbit sums. With \(L(u,v)=\mathcal S\langle T_u,T_v\rangle\), it computes
\[
 A_{ij}=|O_i|\sum_{\rho\in R}\sum_{\pi\in C}\operatorname{sgn}(\pi)
                             \sum_{v\in O_j} L(u_i,\rho\pi v).       \tag{6}
\]
Indeed \(L(\alpha u,\alpha v)=L(u,v)\). The two signed column sums in (3) reduce to a single signed sum times \(|C|\) by reindexing. The sum over \(O_i\) is \(|O_i|/|R|\) times the sum over \(R\). Moving each row permutation to the right argument and using inversion in \(R\) gives (6). In the code the sum over \(\rho\) counts each member of the row orbit of \(\pi v\) with multiplicity \(|R|/|R(\pi v)|\), where the denominator denotes the orbit size.

In every scalar product replace \(g_{ii}\) by 1 and sort the remaining edge codes. All resulting monomials have degree at most six. There are \(\binom{27}{6}=296010\) such monomials in the 21 formal off-diagonal variables. The verifier lists their permutation orbits by applying every relabeling to the first unseen member. It accumulates coefficients relative to **averages** of these monomials. A determinant is expanded as a signed sum over 24 bijections. After multiplication by the least common multiple of the \(s\)'s, the two sides of (5) agree in all 268 orbit coefficients by integer comparison.

For a block of size \(n=\dim Q\), the verifier checks positive definiteness of the integer matrix
\[
 B=\lfloor 10^{13} Q/D\rfloor_{\rm entrywise}-nI.
\]
The successive pivots of fraction-free elimination are its leading principal minors. The verifier checks every division for exactness and every such pivot for strict positivity. Sylvester's criterion gives \(B>0\). The matrix \(10^{13}Q/D-B\) is \(nI\) plus a symmetric matrix with entries in \([0,1)\). This latter matrix has operator norm at most \(n\) by the absolute row sums. Thus \(Q>0\), with no floating-point rounding in the check.

Run the following from the repository root using Python 3.10 or later.

~~~sh
python3 -I -B -W error scripts/verify.py 7
~~~

The program checks 33 positive matrices of orders 1 through 58 and reports agreement in all 268 orbit coefficients. The certificate has SHA-256 checksum
~~~text
166100dfd18e1acb224739643975b0f69f53cfd51f137a3e1f6c192f65bf959e
~~~
