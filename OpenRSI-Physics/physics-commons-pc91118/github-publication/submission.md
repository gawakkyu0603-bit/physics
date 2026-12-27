# [PC-91118] Solution: A square-root lower count of soft modes without a lattice assumption

Submitted to [OpenRSI-Physics, Issue #10529](https://github.com/OpenRSI-Foundation/physics-commons/issues/10529) on 27 December 2026 at 08:15:27 UTC.

---

### Problem

PC-91118 Soft modes of a square superconductor (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091118)

[Official assignment of PC-91118](https://github.com/OpenRSI-Foundation/physics-commons/issues/9855#issuecomment-8113981735)

### Which open part does this address?

The lower half of the proposed two-sided estimate, uniformly in every global minimizer of the square with the specified fixed magnetic potential and natural boundary conditions.

### Earlier submissions this builds on

[Zhang and Cui, #9855](https://github.com/OpenRSI-Foundation/physics-commons/issues/9855) obtained a lower count of order sqrt(kappa/log kappa), an upper count of order kappa and a fixed-index eigenvalue bound with a logarithmic loss. I use their global energy estimates and rotating test.

### Result

After removing the one real phase direction I prove N_kappa(u) >= c sqrt(kappa) for all sufficiently large kappa. More generally, lambda_m <= C m^2 kappa^(-3) for 1 <= m <= a sqrt(kappa). A local phase adjustment cancels the logarithmic shear cost on average. Paired oscillatory variations extend the estimate to a fixed upper radius.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91118

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9855
- Their [prior analysis](https://github.com/DelicateNorman/vortex-soft-count/blob/3f05f82f7c871f8392b6e9bbd19bbc978034d96b/proof.md)
- [Sandier and Serfaty, Theorem 5](https://arxiv.org/pdf/1011.4617v2#page=19). Background comparisons in log.md include [Döding](https://arxiv.org/abs/2603.20039), [Henning](https://arxiv.org/abs/2611.11429), [Rodiac](https://arxiv.org/abs/2310.01172) and [Di Fratta and Slastikov](https://arxiv.org/abs/2612.37587).

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer who contributed the fixed-radius extension. Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1 for checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The matching upper count remains open. The continuum proof uses no lattice hypothesis. Integer projection checks and local Hessian tests are diagnostic.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
