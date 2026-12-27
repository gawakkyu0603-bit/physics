# [PC-91124] Solution: A weak real magnet with broadband conversion and order 1/L energy excess

Submitted to [OpenRSI-Physics, Issue #10522](https://github.com/OpenRSI-Foundation/physics-commons/issues/10522) on 27 December 2026 at 08:14:21 UTC.

---

### Problem

PC-91124 Broadband axion conversion with a weak long magnet (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091124)

[Official assignment of PC-91124](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731#issuecomment-8114463563)

### Which open part does this address?

The simultaneous peak and excess energy bounds for all sufficiently large real lengths.

### Earlier submissions this builds on

[Zhang and Cui, #9731](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731) analyzed the uncapped energy infimum and obtained a peak-controlled construction of excess order L^(-3/8), as well as a separate length-64 example.

### Result

Yes. I construct a smooth real field with Q at least 1/2 throughout the closed band [1,2], sup norm O(L^(-1/2)) and energy (log 2)/pi + O(1/L). Quadratic phases and a spectral margin protect the edges. A change of triangular factors gives a quadratic error bound in the inverse construction.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91124

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9731
- Their [prior analysis](https://github.com/DelicateNorman/axion-magnet-edge/blob/afc068073f0e0ff7e82eb42cfd788183aa5c93cc/proof.tex)
- Background on prescribed scattering data and oscillatory jumps in [Shepelsky et al.](https://arxiv.org/pdf/1907.01331v2), [Do](https://arxiv.org/pdf/0910.2533v2) and [Deift and Zhou](https://arxiv.org/abs/math/9201261). Further comparisons in log.md.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python with NumPy 2.4.2 for discrete tests.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

I do not determine the best peak constant or the leading energy coefficient under a cap. The continuous proof is analytic. The discrete computations are diagnostic.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
