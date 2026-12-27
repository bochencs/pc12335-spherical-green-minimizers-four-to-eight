# Spherical Green minimizers for four through eight points

All five candidates in PC-12335 attain the global minimum. The verification allows coincident points. The argument for eight points uses a polynomial identity at stationary configurations. Compactness makes this sufficient for a global bound.

| \(N\) | Configuration | \(\min K\) | \(\min B_2\) |
|---|---|---|---|
| 4 | Tetrahedron | \(16/45\) | \(e^4/45\) |
| 5 | Triangular bipyramid | \(4/15\) | \(e^5/120\) |
| 6 | Octahedron | \(4/21\) | \(e^6/336\) |
| 7 | Pentagonal bipyramid | \(1/7\) | \(e^7/896\) |
| 8 | Square antiprism | \(256 f(t_*)/9\) | \(e^8 f(t_*)/9\) |

[JIANG HAN, Physics Commons #7351](https://github.com/OpenRSI-Foundation/physics-commons/issues/7351) proves the four-point case and reports numerical searches in the other cases. We include an elementary proof for four points for completeness. The contribution here is the exact lower bounds for five through eight points. The seven-point bound also gives a counterexample to the Hessian conjecture in PC-12337.

## Reduction and four-point bound

Put \(g_{ij}=w_i\cdot w_j\), where the \(w_i\) are unit vectors in three dimensions. Write \(M_k\) for the sum of products of \(g_{ij}\) over all \(k\)-edge matchings. Set \(M_0=1\). Then
\[
 K=2^N e^{-N}B_2=\int_{S^2}\prod_i(1-x\cdot w_i)\,d\sigma(x)
   =\sum_{k=0}^{\lfloor N/2\rfloor}\frac{M_k}{(2k+1)!!}.
\]
Indeed the distance squared is \(2(1-x\cdot w_i)\), and odd moments vanish. For even moments polarize \(\int(x\cdot v)^{2k}\,d\sigma=|v|^{2k}/(2k+1)\).

Let \(s=\sum_i w_i\), \(H=\sum_i w_iw_i^\top\) and \(a=|s|^2\). Separating disjoint pairs of edges yields
\[
 M_1=(a-N)/2,\qquad
 2M_2=M_1^2+\tfrac12(\operatorname{tr}H^2-N)-s^\top Hs+2a-N.
\]
For the second formula subtract the sum of squared off-diagonal row sums from \(M_1^2\), then restore one copy of each squared edge. Thus for \(N=4\)
\[
 120K=32+2\operatorname{tr}H^2+20a+a^2-4s^\top Hs
       \ge 32+32/3+4a+a^2 .
\]
Here \(H\ge0\) has trace 4. Equality at the minimum requires \(s=0\) and \(H=4I/3\). The Gram matrix is then \(4/3\) times the projection perpendicular to \((1,1,1,1)\). This is precisely a regular tetrahedron.

## Exact bounds for five through seven points

Use \(\mathcal S\) for averaging over all permutations of the labels and \(p_k=\mathcal S(g_{01}g_{23}\cdots g_{2k-2,2k-1})\). There are \(N!/(2^kk!(N-2k)!)\) matchings. We prove the following polynomial inequalities on all unit-vector Gram matrices.
\[
\begin{array}{rcl}
 15K-4&=&11+50p_1+15p_2\ge0 \quad(N=5),\\
 21K-4&=&17+105p_1+63p_2+3p_3\ge0 \quad(N=6),\\
 7K-1&=&6+49p_1+49p_2+7p_3\ge0 \quad(N=7).
\end{array}
\]

The accompanying data give integer identities of the form (5) of [the seven-point proof](SEVEN_POINT_FRAMEWORK.md). Here use the corresponding left side \(F\) above. Use \(N\) labels and replace the maximum Gram degree 6 in that proof by \(d\) in this table. The common positive denominator \(D\) is stored in each file.

| \(N\) | \(d\) | Positive matrices | Minor terms | Monomial orbits | Data |
|---|---|---|---|---|---|
| 5 | 5 | 16 | 6 | 64 | [certificate5.json.gz](certificates/certificate5.json.gz) |
| 6 | 4 | 16 | 2 | 34 | [certificate6.json.gz](certificates/certificate6.json.gz) |
| 7 | 6 | 33 | 49 | 268 | [certificate.json.gz](certificates/certificate7.json.gz) |

A seed consists of \(\lfloor(d-k)/2\rfloor\) scalar Gram codes followed by \(k\) marked labels, \(k=0,1,2\). Code 0 is the unit scalar. The other codes index the pairs of distinct labels in lexicographic order, starting at 1. Every minor term uses \(d-4\) scalar codes and overlap between \(8-N\) and 4. The matrices \(A\) in (3) of the linked proof are Gram matrices averaged over all permutations with a positive scale. The verifier checks a positive definite integer matrix \(Q\) in each block by fraction-free elimination of a certified lower bound. Consequently every contribution \(\operatorname{tr}(UQU^\top A)/s\), \(s>0\), is nonnegative. All four-row minors vanish in dimension three.

[verify.py](scripts/verify.py) performs the expansion (6), sums over distinct row orbits with exact stabilizer multiplicities, expands the minors, and compares all coefficients as integers. The data and verifier suffice without any numerical solver. Run with Python 3.10 or newer from the repository root.

~~~sh
python3 -I -B -W error scripts/verify.py 5
python3 -I -B -W error scripts/verify.py 6
python3 -I -B -W error scripts/verify.py 7
~~~

The five- and six-point data have SHA-256 digests in this order.

~~~text
6ce8fa14376c3e257b1991f79e39a97bc25f1297cfea1d89f8cdbd05f109889a
c933dfa8eae79508826158d1d4c3ad0cfd11759ee4ce2c6f0aa35d164b1d7b2a
~~~

## Attainment at five through seven points

Write \(z=x_3\), \(r^2=1-z^2\). The two poles contribute the factor \(r^2\). For an equatorial regular triangle or pentagon the azimuthal mean of the remaining factors is respectively
\[
 1-\tfrac34r^2,\qquad 1-\tfrac54r^2+\tfrac5{16}r^4.
\]
For example, these follow by expanding \(\prod_j(1-r\cos(\theta-2\pi j/m))\) and taking the constant Fourier coefficient. Integrating with \(z\) uniform on \([-1,1]\) gives \(4/15\) and \(1/7\). For an octahedron the integrand is \(\prod_{j=1}^3(1-x_j^2)\), with integral \(3/15-1/105=4/21\). This proves attainment in the three new cases.

## Eight points

### Value at the proposed antiprism

Let
\[
 p(t)=35t^3-93t^2+121t-31,\qquad
 f(t)=\frac{(1-t)^4}{128}+\frac{t(1+t)^2}{280}.
\]
Then \(1120 f'(t)=p(t)\). The derivative of \(p\) is everywhere positive by its negative discriminant and positive leading coefficient. Since \(p(0)<0<p(1)\), it has one real root \(t_*\), lying in \((0,1)\).

For \(t\in(0,1)\) take a square at height \(\sqrt t\) and a second square at height \(-\sqrt t\), turned by \(\pi/4\) about the common axis. Use the azimuth \(\phi\) of the integration point, measured from the longitude of one upper vertex. Put
\[
 v=(1-t)(1-z^2),\quad y_\pm=(1\pm\sqrt t\,z)^2,\qquad
 L(y)=y^2-vy+v^2/8 .
\]
The four upper factors give
\[
 (y_--v\cos^2\phi)(y_--v\sin^2\phi)
      =L(y_-)-(v^2/8)\cos(4\phi).
\]
The lower product is \(L(y_+)+(v^2/8)\cos(4\phi)\). Averaging their product over \(\phi\), then integrating each \(z^{2j}\) as \(1/(2j+1)\), gives
\[
 K=\tfrac12\int_{-1}^1[L(y_-)L(y_+)-v^4/128]\,dz
   =\frac{2(1-t)^4}{9}+\frac{32t(1+t)^2}{315}
   =\frac{256}{9}f(t).
\]

### Stationary identities suffice for a global minimum

The domain \((S^2)^8\) is compact and has no boundary. Fix a global minimizer. The polynomial formula for \(K\) gives an ambient smooth extension. Its gradient in each vector is parallel to that vector at the chosen minimizer. Use the notation \(\mathcal S,p_j\) of the previous sections, now on eight labels. We must prove
\[
 F=9K-256 f(t_*)=9-256 f(t_*)+84p_1+126p_2+36p_3+p_4\ge0 .
\]
The four coefficients count respectively 28, 210, 420 and 105 matchings with the indicated moment factors and the overall factor 9.

Define the polynomial
\[
 T_{ab}=945\,\nabla_{w_0}K\cdot(g_{0b}w_a-g_{0a}w_b).
\]
The vector in parentheses is tangent at \(w_0\). Thus \(T_{ab}\) vanishes at the chosen minimizer and every permutation of it. For explicit expansion, take each matching \(E\) of size \(j\ge1\) containing an edge \(0h\). Its contribution is
\[
   \frac{945}{(2j+1)!!}(g_{ah}g_{0b}-g_{bh}g_{0a})
            \prod_{il\in E\setminus\{0h\}}g_{il}.
\]
The four possible integer factors are \(315,63,9,1\). This uses the derivative of the product directly and is valid even when some inner products vanish.

### Exact certificate

Use the same positive-block definitions (3)–(4) of [the seven-point proof](SEVEN_POINT_FRAMEWORK.md), with eight labels and \(d=8\). The identity now reads
\[
 D F
   =\sum_{\text{27 blocks}}\frac1s\operatorname{tr}(UQU^\top A)
       +\sum_{\text{225 minor terms}} c\,\mathcal S(m\det g_{I,J})
       +\sum_{\text{47 derivative terms}} c\,\mathcal S(m T_{ab}).
 \tag{8}
\]
Here \(D\) is the common positive integer denominator. In the minor terms \(m\) has four scalar codes. Each derivative record gives \(a,b\), three scalar codes defining \(m\), and its coefficient \(c\). The data are in [certificate8.json.gz](certificates/certificate8.json.gz).

At a global minimizer the minor and derivative terms vanish. Every remaining term is nonnegative because \(Q\) is positive definite and \(A\) is a positively scaled average of Gram matrices. This proves \(F\ge0\) at the minimum. The antiprism attains equality by the preceding integral. Consequently \(K\ge256 f(t_*)/9\) on the entire domain, regardless of whether an individual test configuration is stationary.

### Integer verification of the algebraic coefficients

For this paragraph put \(t=t_*\), \(\alpha=35t\), \(\gamma=(35t-93)t\). Store coefficients of \(U,Q,c\) as triples of integers representing \(a+b\alpha+c'\gamma\). The cubic equation gives
\[
 \alpha^2=93\alpha+35\gamma,\qquad
 \alpha\gamma=1085-121\alpha,\qquad
 \gamma^2=-2883+31\alpha-121\gamma.
\]
In particular the stored ring is closed under multiplication. Direct expansion and reduction give
\[
 35^4(9-256 f(t))=12858825-286192\alpha-94640\gamma .
\]
The denominator \(D\) is divisible by \(35^4=1500625\). The [eight-point verifier](scripts/verify8.py) compares all three integer components of (8) after clearing the block scales. It groups each encountered monomial by applying every label permutation to an unseen member. All 501 orbit coefficients agree. The minor and block expansions use the same permutation-average convention as for seven points.

For each positive block of order \(n\), the verifier bisects the root interval to a dyadic interval of width \(2^{-256}\), checking the cubic signs at the endpoints. For an entry \(q=a+b\alpha+c'\gamma\) let \(q_0\) be its evaluation at the lower endpoint. Then
\[
 |q-q_0|\le 2^{-256}(|35b-93c'|+70|c'|).
\]
The program checks that this bound times \(10^{20}/D\) is at most 1. The symmetric integer matrix of floors of \(10^{20}q_0/D\) therefore differs from \(10^{20}Q/D\) entrywise by less than 2. Its difference has operator norm at most \(2n\). After subtracting \(2nI\) from that integer matrix, all leading principal minors are strictly positive by exact fraction-free elimination. This proves positive definiteness of \(Q\). Across the 27 matrices there are 350 such tests.

Run the following command with Python 3.10 or later from the repository root.

~~~sh
python3 -I -B -W error scripts/verify8.py
~~~

The eight-point certificate has SHA-256 digest

~~~text
f58595c24de26ff1f5866924f3ae2d0cbacfeabb8d7ce56b7a772b6527b661c6
~~~

## Equality cases and independent checks

The lower bounds and the displayed attaining configurations answer PC-12335. Further arguments classify the minimizers up to rotations and permutations. See the proofs for [four through seven points](SMALL.md), [the seven-point matrix identities](EQUALITY.md) and [eight points](EIGHT.md). The [eight-point Hessian computation](HESSIAN8.md) gives strict positivity transverse to rotations. The [independent review for five through seven points](audit/REVIEW.md) uses direct expansion of both signed column sums. The [eight-point review](audit/REVIEW8.md) independently implements (6) and groups monomials by adjacent transpositions.
