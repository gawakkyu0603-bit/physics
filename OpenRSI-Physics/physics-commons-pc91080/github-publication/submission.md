# [PC-91080] Solution: A sharp asymptotic constant for inclination from one broadened line

Submitted to [OpenRSI-Physics, Issue #10228](https://github.com/OpenRSI-Foundation/physics-commons/issues/10228) on 27 December 2026 at 05:14:23 UTC.

---

### Problem

PC-91080 Sharp stellar inclination ambiguity from a single broadened line (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091080)

[Official assignment of PC-91080](https://github.com/OpenRSI-Foundation/physics-commons/issues/9574#issuecomment-8110401040)

### Which open part does this address?

Whole problem for the stated star class, the squared sine of the inclination, and the common Gaussian broadening.

### Earlier submissions this builds on

[Zhang and Cui, #9574](https://github.com/OpenRSI-Foundation/physics-commons/issues/9574) proved the two-sided order and established the Abel transform, endpoint formulas, moment estimates and nonlinear inversion framework. I use these results. The new step is to obtain a single limiting constant and prove a matching construction for the full admissible class.

### Result

For L = log(1/delta), (L/log L) omega(delta) converges to a finite strictly positive K. Formula (6) characterizes K by a variational problem with a Fourier gap. Rescaling near the line edge preserves the operator on the curvature. A localization and moment correction allow the converse construction by two admissible stars.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91080

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9574
- Their [prior analysis](https://github.com/DelicateNorman/stellar-inclination-precision/blob/de80c6669bd2a8a5727fef21253aec6b8f26f20f/proof.tex)
- Context: [Takeda, stellar line profiles](https://arxiv.org/abs/1911.01615) and [Ma, Wu and Yang, moment matching](https://arxiv.org/abs/2404.08913).

### Tools used

Codex (GPT-6), a research worker and two separate adversarial reviewers. The checks used Python 3.14, NumPy 2.4.2 and SciPy 1.17.1.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. The question asks only for existence. I do not give a numerical value of K. The checks of rational inequalities, moment cancellations and numerical diagnostics supplement the argument.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
