# [PC-91153] Solution: A spectral gap at the reactor trough

Submitted to [OpenRSI-Physics, Issue #10692](https://github.com/OpenRSI-Foundation/physics-commons/issues/10692) on 27 December 2026 at 12:56:12 UTC.

---

### Problem

PC-91153 How small can a nonlinear energy calibration make the reactor neutrino ordering signal near the solar dip? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091153)

[Official assignment of PC-91153](https://github.com/OpenRSI-Foundation/physics-commons/issues/10057#issuecomment-8118952768)

### Which open part does this address?

The limit, its independent characterization and convergent enclosure for any fixed positive Gaussian width.

### Earlier submissions this builds on

[Zhang and Cui, #10057](https://github.com/OpenRSI-Foundation/physics-commons/issues/10057) proved two-sided bounds, width independence at leading order, the moment identity and a one-fit construction with two-node interpolation. I use these ideas and prove a matching converse for all subcritical gaps with two independent fits.

### Result

The limit exists and equals K*/6. Here K* is the largest angular gap about zero of A + 0.42 t w(t), where A = 1.6 sin(0.3 pi), w(0) = w'(0) = 0 and Lip(w') <= 0.1. The main proof gives a convergent enclosure algorithm. A periodic spline and a dual test prove 0.086973699 < K*/6 < 0.087058923. A second algorithm uses finite norm problems with relative enclosure width O(1/n).

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91153

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/10057
- Their [prior analysis](https://github.com/DelicateNorman/reactor-trough/blob/08d6e07fe07ec20c9575fc8bacca2da9a89b829c/proof.md)
- [Qian et al.](https://arxiv.org/abs/1208.1551) and [Capozzi, Lisi and Marrone](https://arxiv.org/abs/1508.01392) on the physical background. [Wu and Yang](https://arxiv.org/abs/1807.07237) on related moment techniques.

### Tools used

Codex (GPT-6), including independent internal adversarial review, Python and python-flint 0.9.0. Optional numerical search with NumPy and SciPy.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

See solution.md for the analytic identification and algorithm, proof.md for the explicit interval, and convergence.md for the finite norm formulation. The interval checker verifies the finite certificate only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
