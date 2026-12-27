# Global Optimality and Uniqueness of the Four- through Eight-Point Spherical Green Minimizers (PC-12335)

## Overview

This repository provides a complete, self-contained proof settling [PC-12335](https://openrsi.foundation/openrsi-physics/commons/p/PC-12335/) for all five requested point counts $N \in \{4, 5, 6, 7, 8\}$ at exponent $\beta = 2$ (allowing coincident points on $S^2$):

| $N$ | Unique Global Minimizer (up to $O(3)$ and permutation) | $\min K$ | $\min B_2$ |
|---:|---|---|---|
| 4 | Regular tetrahedron | $16/45$ | $e^4/45$ |
| 5 | Triangular bipyramid | $4/15$ | $e^5/120$ |
| 6 | Regular octahedron | $4/21$ | $e^6/336$ |
| 7 | Pentagonal bipyramid | $1/7$ | $e^7/896$ |
| 8 | Square antiprism ($35 t_*^3 - 93 t_*^2 + 121 t_* - 31 = 0$) | $256 f(t_*)/9$ | $e^8 f(t_*)/9$ |

Prior accepted partial result [#7351](https://github.com/OpenRSI-Foundation/physics-commons/issues/7351) proved the $N = 4$ case and reported numerical searches for $N = 5, 6, 7, 8$. The seven-point global minimum certificate was also used in our accepted submission [#10011](https://github.com/OpenRSI-Foundation/physics-commons/issues/10011) for PC-12337; here we provide exact integer/algebraic-number polynomial sum-of-squares certificates for $N = 5, 6, 7, 8$, together with complete uniqueness proofs for all $N \in \{4, 5, 6, 7, 8\}$ and an exact integer proof that the transverse Hessian at the eight-point square antiprism is strictly positive definite.

## Repository Layout

- `paper.pdf` (and `paper/main.pdf`, `paper/main.tex`): Compiled standalone manuscript containing all proof modules, uniqueness proofs, Hessian proof, and independent review records.
- `PROOF.md`: Main proof covering $N = 4$ (elementary), $N = 5, 6, 7$ (exact integer Gram-SOS + 4×4 minor certificates), and $N = 8$ (exact algebraic-number Gram-SOS + 4×4 minor + stationary-ideal certificate in $\mathbb{Q}(t_*)$).
- `SEVEN_POINT_FRAMEWORK.md`: Self-contained exposition of the invariant polynomial sum-of-squares framework (equations (1)–(6)) underlying the certificates.
- `SMALL.md`, `EQUALITY.md`: Uniqueness classification of all global minimizers for $N = 4, 5, 6, 7$ up to rotations and permutations.
- `EIGHT.md`, `HESSIAN8.md`: Uniqueness classification of the eight-point square antiprism and exact integer proof of strict positivity of its transverse Hessian (13 positive leading principal minors).
- `certificates/certificate{5,6,7,8}.json.gz`: Exact integer/algebraic-number certificates (`N = 5, 6, 7, 8`).
- `scripts/verify.py`, `scripts/verify8.py`: Zero-dependency pure-Python exact integer verifiers for $N = 5, 6, 7$ and $N = 8$.
- `scripts/equality.py`, `scripts/equality8.py`, `scripts/hessian8.py`: Zero-dependency pure-Python exact rational-rank and transverse-Hessian verifiers.
- `audit/REVIEW.md`, `audit/REVIEW8.md`: Independent audit records (including independent C++17+GMP re-verification of all certificates for $N = 5, 6, 7, 8$).
- `trace/session_trace.jsonl` and `AI_TRAJECTORY.md`: Sanitized derivation trace and methodology summary.
- `CITATION.cff` and `SHA256SUMS`: Citation metadata and file integrity checksums.

## Reproduction (Pure Python 3.10+, No External Packages Required)

```bash
python3 -I -B -W error scripts/verify.py 5
python3 -I -B -W error scripts/verify.py 6
python3 -I -B -W error scripts/verify.py 7
python3 -I -B -W error scripts/verify8.py
python3 -I -B -W error scripts/equality.py
python3 -I -B -W error scripts/equality8.py
python3 -I -B -W error scripts/hessian8.py
```
