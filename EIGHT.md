# Equality at eight points

The global minimizers at eight points and exponent two are exactly the proposed square antiprisms, up to rotation and permutation. The [independent certificate check](audit/REVIEW8.md) proves the lower bound. We use the certificate only at a minimizing configuration, where the first-order stationarity equations hold.

Let \(t=t_*\in(0,1)\) solve \(35t^3-93t^2+121t-31=0\). The cubic is strictly increasing since its derivative is a quadratic with positive leading coefficient and negative discriminant. Its signs at zero and \(1/3\) are opposite. Put \(a=4(1-t), c=8t\), so \(a>c>0\). The candidate has second moment \(\operatorname{diag}(a,a,c)\).

Use the notation of [SMALL.md](SMALL.md). Label codes below follow the certificate indexing from zero. Let \(Y_v\) denote the signed orbit sum of seed \(v\) before applying the positive quadratic form. For a one-row shape the column sign sum is trivial. The required four equations are

* Order one, shape \([8]\), \(Y_{0000}=0\).
* Order zero, shape \([8]\), \(Y_{0,0,1,14}=m_2^*Y_{0,0,0,0}\) with \(m_2^*=2+(2a^2+c^2)/4\).
* Order two, shape \([8]\), \(Y_{0,0,2,0,1}+(a+c-2)Y_{0,0,0,0,0}=0\).
* Order zero, shape \([7,1]\), \(Y_{0,0,7,13}=0\) for every labeling.

To verify these equations, let \(X=35t\) so \(X^3=93X^2-4235X+37975\). Each signed tensor combination from a column of \(U\) vanishes at equality. Indeed each block is a positive multiple of a finite average of positive definite quadratic forms in those tensors. The average can vanish only if all tensors vanish for every labeling. This works also for the two-row block.

The [exact check](scripts/equality8.py) multiplies each column of \(U\) successively by \(1,X,X^2\), and records triples of integer coefficients in this same basis after multiplication by 35. Every input entry \((p,q,r)\) becomes \((35p,35q-93r,r)\) before the powers of \(X\) are applied. The required right-hand vectors are the four coefficient lists above. For equation two multiply the list by 1225 since \(1225m_2^*=12250-560X+24X^2\). For equation three multiply by 35 since \(35(a+c-2)=70+4X\). Exact integer row operations give rational ranks \(27,18,33,24\), unchanged upon adjoining the respective lists. Running `python3 -I -B -W error scripts/equality8.py` confirms all four rational ranks (`27, 18, 33, 24`). Thus each list gives a genuine vanishing tensor combination.

The first equation gives \(S=0\). Codes 1 and 14 denote disjoint edges 01 and 23. Thus the second equation fixes \(m_2\) to its candidate value. By (1) in [SMALL.md](SMALL.md),
\[
 \operatorname{tr} M^2=2a^2+c^2.
\]
In the third equation the edge 02 and the marked pair 01 share one vertex. Before taking traceless parts and a common constant factor, the two sums are \(2M-M^2\) and \(M\) by the ordered-triple argument in [EQUALITY.md](EQUALITY.md). Consequently \(M^2-(a+c)M\) is scalar. Since \(2a+c=8\), its trace is \(-3ac\). Every eigenvalue equals \(a\) or \(c\), and \(a\ne c\) determines the multiplicities two and one.

For the last equation the second row contains label 7. The two edges 07 and 17 of codes 7 and 13 are centered at that label. The distinct row sum is
\[
 H_7=\sum_{j<k,\ j,k\ne7}g_{7j}g_{7k}=1-s_7/2,
\]
since the off-diagonal row sum equals \(-1\). The sign sum subtracts \(H_0\). Relabeling gives that all \(s_i\) are equal.

Take the simple eigenaxis as the third coordinate, and write \(z_i=(w_i)_3\). We have \(s_i=a+(c-a)z_i^2\), so \(z_i^2=c/8=t\). By balance exactly four points are at each of the two heights. The planar part of \(S=0\) and the off-diagonal axial block of \(M\) force the two groups to have planar sum zero separately. The following lemma completes the classification.

## Two centered rings of four points

Fix any \(0<t<1\). Of all configurations with four points on each of the latitudes \(\pm\sqrt t\), each group having planar sum zero, the minimum is attained exactly by squares with relative twist \(\pi/4\) modulo \(\pi/2\).

Represent the normalized planar components of each group as four complex numbers of modulus one. Their first elementary symmetric function vanishes, hence so does the third by reciprocal conjugation. Their polynomial is even. They form two antipodal pairs, allowing repetitions.

For the upper ring choose pair axes at angles \(\pm\theta\), and for the lower ring at \(\delta\pm\eta\). Write \(u=\cos(2\theta), v=\cos(2\eta), d=\cos(2\delta)\). For an integration point of height \(z\in(-1,1)\) and azimuth \(\phi\), put
\[
 q=(1-t)(1-z^2),\quad C=(1-\sqrt t z)^2-q/2,\quad D=(1+\sqrt t z)^2-q/2 .
\]
Both \(C,D\ge q/2\) since \((1\mp\sqrt t z)^2-q=(z\mp\sqrt t)^2\). Multiplying the two antipodal-pair factors yields the upper-ring product
\[
 C^2-q^2/8+q^2u^2/4-qCu\cos(2\phi)+q^2\cos(4\phi)/8 .
\]
For the lower ring replace \(C,u,\phi\) by \(D,v,\phi-\delta\).

Average their product over \(\phi\) and the two signs of \(z\). Subtract the corresponding value at \(u=v=d=0\). Orthogonality gives
\[
  A(u^2+v^2)+Buvd+q^4u^2v^2/16+q^4d^2/64,
\quad A=\frac{q^2}{8}(C^2+D^2-q^2/4),\quad B=q^2CD/2.
\]
We have \(A>0\) and \(B=2A+q^4/16-q^2(C-D)^2/4\). The difference is therefore bounded below by
\[
 A(|u|-|v|)^2+2A|uv|(1-|d|)
 +\frac{q^4}{64}(2|uv|-|d|)^2
 +\frac{q^2}{4}(C-D)^2|uvd| .
\]
For \(z\ne0\) these terms vanish simultaneously only at \(u=v=d=0\). This proves the lemma by integration, with coincident points included.

For these squares, averaging over azimuth gives \((C^2-q^2/8)(D^2-q^2/8)-q^4/128\). Replacing every \(z^{2j}\) by \(1/(2j+1)\) gives
\[
 K=\frac{256}{9}\left(\frac{(1-t)^4}{128}+\frac{t(1+t)^2}{280}\right).
\]
The derivative of the expression in parentheses equals \((35t^3-93t^2+121t-31)/1120\). Thus the unique optimal height parameter in this class is \(t_*\).
