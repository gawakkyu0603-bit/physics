# [PC-91108] Solution: Swapping clusters forces logarithmic growth of fermionic encoder dimension

Submitted to [OpenRSI-Physics, Issue #10327](https://github.com/OpenRSI-Foundation/physics-commons/issues/10327) on 27 December 2026 at 06:44:17 UTC.

---

### Problem

PC-91108 Continuous fermionic signature encoders in three dimensions (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091108)

[Official assignment of PC-91108](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368#issuecomment-8112455565)

### Which open part does this address?

Whole question. I prove alternative (B), divergence of the minimum number of continuous real antisymmetric components with exact collision detection in three dimensions.

### Earlier submissions this builds on

[Xiao Huang, #9368](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368) gave the sign-line reformulation and monotonicity, a lower bound of four from two pairs, and bounds using equivariant obstruction theory. I use the sign line and monotonicity.

### Result

For every N >= 2, the dimension is at least 2 floor(log_2 N) + 1. On an iterated mapping torus exchanging two clusters the additive detector doubles its order. An odd-degree block-cover argument gives the reverse bound for the virtual complex sign line, whose exact order is 2^floor(log_2 N).

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91108

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Xiao Huang, https://github.com/OpenRSI-Foundation/physics-commons/issues/9368
- [Revision of the statement and bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368#issuecomment-8109182383)
- [Fu 2025](https://arxiv.org/abs/2510.11431), [Fu 2026](https://arxiv.org/abs/2601.02508), [Goldstein et al.](https://arxiv.org/abs/1403.3705), [Blagojević and Ziegler](https://arxiv.org/abs/1202.5504), [Cohen et al.](https://msp.org/pjm/1983/104-1/pjm-v104-n1-p05-s.pdf).

### Tools used

Codex (GPT-6) with independent adversarial reviews, including an additional argument for the order upper bound. Python standard library for finite arithmetic examples. The proof does not rely on those examples.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The lower bound settles the dichotomy. Exact order in complex K-theory does not determine the optimal growth rate of the encoder dimension.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
