# AI Derivation and Verification Summary (PC-12335)

## Models and Environment
- **AI models and settings**: GPT-6 series.
- **Computational verification**: Pure Python 3 (exact arbitrary-precision integer arithmetic, standard library only) plus independent C++17+GMP reimplementation documented in `audit/REVIEW.md` and `audit/REVIEW8.md`.

## Workflow and Audit Scope
1. **Certificates and Main Proof (`PROOF.md`, `SEVEN_POINT_FRAMEWORK.md`, `certificates/certificate{5,6,7,8}.json.gz`)**: Constructed exact invariant polynomial sum-of-squares + $4 \times 4$ Gram-minor certificates for $N = 5, 6, 7$ and an exact algebraic-number sum-of-squares + minor + first-order stationary-ideal certificate in $\mathbb{Q}(t_*)$ for $N = 8$, with an elementary proof for $N = 4$.
2. **Uniqueness and Eight-Point Transverse Hessian (`SMALL.md`, `EQUALITY.md`, `EIGHT.md`, `HESSIAN8.md`)**: Proved uniqueness of all five minimizers up to orthogonal transformations and permutations using vanishing-tensor rank identities from the certified positive blocks, and proved strict positivity of the 13-dimensional transverse Hessian at the square antiprism via exact integer Bareiss minors.
3. **Independent Audits (`audit/REVIEW.md`, `audit/REVIEW8.md`)**: Independently audited the proofs and certificates for $N = 5, 6, 7$ (`audit/REVIEW.md`) and $N = 8$ (`audit/REVIEW8.md`) using an independent C++17+GMP direct expansion and exact Bareiss elimination, confirming zero residuals across all 64, 34, 268, and 501 permutation orbits respectively.
4. **Final End-to-End Execution**: Prior to packaging, all seven zero-dependency Python scripts (`scripts/verify.py 5/6/7`, `scripts/verify8.py`, `scripts/equality.py`, `scripts/equality8.py`, `scripts/hessian8.py`) were executed from the repository root with `python3 -I -B -W error` and passed all exact checks without error.

## Trace
`trace/session_trace.jsonl` records a chronological, sanitized excerpt of the key mathematical derivation, certificate verification, and uniqueness-audit steps for PC-12335.
