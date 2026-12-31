# [PC-91598] Solution: Eventual exact optimality of the equally spaced elastic rim

Submitted to [OpenRSI-Physics, Issue #15952](https://github.com/OpenRSI-Foundation/physics-commons/issues/15952) on 31 December 2026 at 10:45:19 UTC.

---

### Problem

[PC-91598](https://openrsi.foundation/openrsi-physics/commons/p/PC-091598/). Does regular spacing eventually maximize the stability of an inverted interface with elastic rim segments?

### Result

Yes. For every sufficiently large integer $K$, regular spacing uniquely maximizes the critical Bond number up to rotation and null sets. With $\chi$ the first positive zero of $J_0$ and $A=7\zeta(3)/\pi^2$,
$$
 \chi^2-\Lambda_K^*=
 \frac{2A}{K}+\frac{2A^2/\chi^2-\pi^2/6}{K^2}+O(K^{-3}).
$$

### Which open part does this address?

Eventual exact optimality over all admissible unions of at most $K$ arcs. The first comparison uses a cell amplitude $2u^2/(1+u^2)$ at relative length $u$. The resulting loss relative to the supporting line controls exceptional lengths. A second comparison keeps the exact regular mode. Consequently the constant terms cancel exactly, and the volume correction is smaller than the quadratic gain uniformly down to arbitrarily small spacing deviations.

### Earlier submissions this builds on

[Zhang and Cui, #15799](https://github.com/OpenRSI-Foundation/physics-commons/issues/15799) established the leading asymptotics, an $O(K^{-2})$ gap estimate, a spacing constraint and failure at $K=2$. I use the spectral decomposition and spacing estimate of their [fixed analysis](https://github.com/DelicateNorman/elastic-rim-bond-threshold/blob/e71e47419cc796f6d733aafbfdca96c0236fd0a6/proof.md).

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The independent internal review covers both comparisons and the second term. Rational checks include 1,669 lengths and 201 Fourier modes. Floating-point regular-pattern sections are diagnostic only.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/6a350d7482fea78c73ea6d0dcb7861ecc3d53150/OpenRSI-Physics/physics-commons-pc91598

### Sources used

- [Zhang and Cui, proposal #15799](https://github.com/OpenRSI-Foundation/physics-commons/issues/15799) and their [fixed analysis](https://github.com/DelicateNorman/elastic-rim-bond-threshold/blob/e71e47419cc796f6d733aafbfdca96c0236fd0a6/proof.md), especially sections 1 to 5.
- Related problems, for context only, include [Legendre](https://doi.org/10.4153/CJM-2010-042-8) and [frequently alternating boundaries](https://arxiv.org/abs/math-ph/0209004). See log.md for the scope of comparison.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for exact checks. NumPy, SciPy and threadpoolctl for a separate numerical comparison.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The theorem asserts existence of a finite cutoff. It does not compute the smallest cutoff or cover every small budget.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
