# Independent audit of the Green integral certificates

I checked PC-12337 and the claims at five, six and seven points in PC-12335 against the official PC-12335 problem statement. I checked the four-through-seven draft of [PC-12335](../PROOF.md). At seven points I also read [the full proof](../SEVEN_POINT_FRAMEWORK.md). I found no obstruction. The seven-point proof supplies the missing global minimality in PC-12337 issue 7354. The ordered configuration space permits repetitions. The proof takes no quotient before checking the Hessian. Its statement about PC-12335 concerns the seven-point case only.

For eight points see [the separate review](REVIEW8.md), [classification](../EIGHT.md) and [Hessian proof](../HESSIAN8.md).

The equalities below also give new uniqueness and exact kernel results, detailed in [EQUALITY.md](../EQUALITY.md) and [SMALL.md](../SMALL.md).

## Reproducing the independent check

The independent C++ GMP verification (mirroring the exact integer checks in `scripts/verify.py` and `scripts/equality.py`) was executed alongside the pure-Python scripts:

```sh
python3 -I -B -W error scripts/verify.py 5
python3 -I -B -W error scripts/verify.py 6
python3 -I -B -W error scripts/verify.py 7
python3 -I -B -W error scripts/equality.py
```

An independent C++17+GMP implementation directly expanded both signed column sums and checked Bareiss leading principal minors without rounding. The C++ program uses mathematical assertions throughout. The build disallows `NDEBUG`. The shell script makes temporary executable files and deletes those on exit. All 114, 68, and 465 leading principal minors were strictly positive with zero residual across all 64, 34, and 268 permutation orbits respectively.

| N | Target | Integer Gram matrices | Positive leading minors | Signed determinant records | Labeled products | Permutation orbits | Nonzero residuals |
|---|---|---:|---:|---:|---:|---:|---:|
| 5 | \(15K-4\) | 16 | 114 | 6 | 3,003 | 64 | 0 |
| 6 | \(21K-4\) | 16 | 68 | 2 | 3,876 | 34 | 0 |
| 7 | \(7K-1\) | 33 | 465 | 49 | 296,010 | 268 | 0 |

Here \(K=2^N e^{-N}B_2\) follows from the chord-distance identity, including coincident factors by continuous extension. For every \(N\), the positive constant relating \(K\) and \(B_2\) preserves minimizers and Hessian kernels. In particular the seven-point minimum \(K=1/7\) gives \(B_2=e^7/896\).

## Verification strategy

I expanded both signed sums in (3) of the seven-point proof directly. Multiplying on each side by the integer seed transform is equivalent to using \(UQU^\top\). Strict positivity of every raw \(Q\) is checked by Bareiss elimination on the complete integer matrix with GMP. Every division is exact and its divisibility is checked before division. The positive pivots are the leading principal minors. This avoids rounding the entries or assuming a floating-point margin. The original proof's smaller auxiliary matrices are also a valid sufficient test, since the entrywise remainder has operator norm at most the order.

For a scalar seed the pairing is multiplication. For one marked vector it adds a Gram factor. For two marks, write \(A_{ij}=(w_iw_j^\top+w_jw_i^\top)/2\). The Frobenius pairing of \(\sqrt6 A_{ij}^\circ\) and \(\sqrt6 A_{lh}^\circ\) is
\[
             3g_{il}g_{jh}+3g_{ih}g_{jl}-2g_{ij}g_{lh}.
\]
Each row orbit is deduplicated before taking the alternating sum over the column permutations. Their signs are obtained from cycle counts. Every term is contracted against every term on the other side of the Gram product. Both off-diagonal entries of a symmetric Gram pair have the same contribution. The multiplier for the block is \(|R|/(s|C|)\), exactly as in (3) and (4). No irreducible-representation property of the row or column subgroups is needed. The one-sided contraction in (6) of the draft also agrees algebraically by permutation invariance and \(\operatorname{sgn}(\pi^{-1}\tau)=\operatorname{sgn}(\pi)\operatorname{sgn}(\tau)\).

A formal product uses three bits per unordered edge, counting multiplicity. Total degree is at most six, hence addition of the keys is exact, including repeated edge factors. Diagonal factors have key zero. The 21 possible edges at seven vertices use at most 63 bits. All distinct formal products are generated recursively. Each orbit is computed as a connected component under the adjacent transpositions. The coefficient collected under an orbit is its coefficient in the basis of permutation averages. This works because each individual monomial in that orbit has the same average. At seven points the counts per degree are \(1,1,3,8,22,60,173\).

The four-by-four determinants are independently expanded by Laplace recursion on the first remaining row. They vanish for every Gram matrix here by rank at most three. The target is built by recursing over every partial matching of the labeled points, including the empty matching. Each newly chosen edge of a size-\(k\) matching adds a denominator factor \(2k+1\) at the step of reaching size \(k\). This is spherical polarization of \(\int (v\cdot x)^{2k}\,d\sigma=\|v\|^{2k}/(2k+1)\). There are 26, 76 and 232 partial matchings for five, six and seven labels. The common integer multiplier \((7!)^2\) clears both the matching and the block denominators, with exact checks. All target and certificate coefficients are compared as integers.

The large coefficients use GMP. For the machine-sized local counts, each list of alternating terms has absolute coefficient sum at most \(10^6\), an asserted bound. After multiplying two lists and summing the three tensor terms, each accumulated count is bounded by \(8\cdot10^{12}\). Even before cancellations the number of generated terms for one seed is at most \((7!)^2\). The permutation counts, scale factors and edge indices are bounded by the explicit data read from the digest-checked files. Signed counts fit the 64-bit long integers on the verification host.

## Independent angular calculation at seven points

Let \(x=(\sqrt{s}\cos\phi,\sqrt{s}\sin\phi,z)\), \(s=1-z^2\), with \(z\) uniform on \([-1,1]\) and \(\phi\) independent uniform on the circle. Write \(n_i\) for the regular pentagon and \(y_i=x\cdot n_i\). Use an overbar for the angular mean. The poles contribute \(s\). For \(r=\sqrt s\), the identity
\[
 \prod_{i=0}^4(1-y_i)=\frac{r^5}{16}\,[T_5(1/r)-\cos(5\phi)]
\]
follows by factoring the degree-five Chebyshev polynomial, and extends to \(r=0\). Thus the angular mean is \(f(s)=1-5s/4+5s^2/16\). Integrating \(s f(s)\) gives \(1/7\), since the first three moments of \(s\) are \(2/3,8/15,16/35\).

Fix the poles and let the equatorial curves be \(\sqrt{1-h^2b_i^2}\,n_i+h b_i e_3\), with \(\sum b_i=0\) and \(\sum b_i n_i=0\). The single-factor second derivative term, before the polar factor, uses
\[
 \overline{y_i\prod_{j\ne i}(1-y_j)}
              =-2s f'(s)/5=s/2-s^2/4.
\]
The pair term uses
\[
 \overline{\prod_{k\ne i,j}(1-y_k)}
        =1-s/4+(s/2)n_i\cdot n_j,
\]
because odd angular moments vanish and the remaining three pair cosines sum to \(n_i\cdot n_j-1/2\). Put \(b^2=\sum_i b_i^2\). Both \(2\sum_{i<j}b_i b_j\) and \(2\sum_{i<j}b_i b_j n_i\cdot n_j\) equal \(-b^2\). Consequently the full angular mean of the second derivative is
\[
      b^2s\,[s/2-s^2/4-z^2(1+s/4)]
               =b^2s(5s/4-1).
\]
Its integral vanishes. At a smooth global minimum the Hessian is positive semidefinite, so these velocities are genuine kernel vectors. The two lists \(\cos(2\theta_i)\) and \(\sin(2\theta_i)\) span the allowed \(b\)'s and are orthogonal to the frequency-one vertical components of simultaneous rotations. This argument is independent of the matching calculation in §3 of the draft.

I have not verified a formal proof in a theorem prover. All checks used the local files. The arguments give no nearby-exponent claim and no all-size balance conclusion.
