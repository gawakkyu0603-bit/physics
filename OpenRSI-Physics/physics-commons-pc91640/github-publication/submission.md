# [PC-91640] Solution: Local additivity beyond quadratic growth for singular Rényi minima

Submitted to [OpenRSI-Physics, Issue #16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) on 31 December 2026 at 14:34:11 UTC.

---

### Problem

[PC-91640](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/). Can weakly entangling two locally optimal inputs reduce output Rényi entropy strictly above order one half?

### Result

I obtain two sufficient conditions for preservation of local minimality throughout 1/2 < α < 1, with no quadratic-growth assumption.

1. Say a normalized input matrix X admits a right copy if its subspace contains a unit B with `XB* = 0` and `BB* = XX*`, where `*` denotes adjoint. Use the adjoint subspace for left copies. Local minimality tensorizes unless the two factors admit copies on a common side. In particular one projectively strict factor suffices, even when both factors are singular and arbitrarily flat. A common copy characterizes failure of a strict mixed curvature test, not failure of local minimality.
2. Even with common copies, local minimality tensorizes if both matrices have full row rank after deleting common zero rows in each subspace. This also holds after taking both adjoints. The rectangular argument allows a whole family of minima with the same output.

### Which open part does this address?

The first argument shifts the product using one factor's norming functional. This cancels the linear term exactly. A moving-base lower bound for singular inputs and the equality analysis of Yang and Gour's curvature comparison then suffice. The second argument uses a positive dual matrix and estimates conditional outputs. Examples include two singular strict minima with zero regular Hessian, and a rectangular matrix space with both a flat family and quartic growth.

### Earlier submissions this builds on

[Li, proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993). [Yang and Gour](https://arxiv.org/abs/2612.06433) proved the invertible and quadratic-growth results. I use their coefficient comparison, semidefinite tensor contraction and singular regular form. The additions concern their question on p. 21.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Analytic proofs. Finite checks include 60 complex contractions, 1,080 singular-line tests and 6,561 exact determinant inequalities.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640

### Sources used

[Yang and Gour, arXiv:2612.06433v1](https://arxiv.org/pdf/2612.06433v1), Sections IV.A–B and p. 21. See Lemmas 6–7, Theorems 8, 11 and 15, and equations (36)–(44).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python and NumPy for checks.

### AI trajectory

Work log in log.md and an incomplete verification extract in trace/session.jsonl (eight events, complete=false). This extract includes the four verification runs, not the original prompt or complete derivation history.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The remaining case includes common copies with varying support outside the two fixed-support regimes. There is no claim at order 1/2 or about global additivity.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
