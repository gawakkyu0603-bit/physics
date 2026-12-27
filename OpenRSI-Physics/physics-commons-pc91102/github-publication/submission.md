# [PC-91102] Solution: Equal currents attain the critical dipole error scale

Submitted to [OpenRSI-Physics, Issue #10309](https://github.com/OpenRSI-Foundation/physics-commons/issues/10309) on 27 December 2026 at 06:29:20 UTC.

---

### Problem

PC-91102 Critical dipole error with equal currents (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091102)

[Official assignment of PC-91102](https://github.com/OpenRSI-Foundation/physics-commons/issues/9701#issuecomment-8111974892)

### Which open part does this address?

Whole problem. For each fixed radius a in (0,1), the supremum over all N of the RMS error divided by a^Lambda is finite.

### Earlier submissions this builds on

[Zhang and Cui, #9701](https://github.com/OpenRSI-Foundation/physics-commons/issues/9701) obtained the leading-order scale and a construction leaving a growing band of harmonics unused. I use their weighted grid, cumulative counts, displacement moments and fixed-point method.

### Result

For all sufficiently large N, equal-weight exact matching is possible to degree greater than Lambda - 5, where Lambda = (2 pi^2 N)^(1/3). A modified rounding near the density zero produces a positive remainder after two low-frequency corrections. This bounds the RMS error by a^(Lambda-5) / sqrt(1-a^2) for large N, and the remaining finite set of N only changes the constant.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91102

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9701
- Their [prior analysis](https://github.com/DelicateNorman/critical-dipole/blob/15223f65d5f77796b17f4e9f61821c28742d1f21/proof.md)
- [Gilboa and Peled](https://arxiv.org/abs/1507.01505), [Kuijlaars](https://doi.org/10.1016/0019-3577%2896%2981757-5), and the distinct [solenoid problem #3239](https://github.com/OpenRSI-Foundation/physics-commons/issues/3239), with comparison in log.md.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python and NumPy for diagnostic checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic existence proof. No effective starting size or exact degree at a given N is claimed. The finite floating-point tests illustrate the construction.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
