# [PC-91106] Solution: Two global classes of detunings satisfying the axial polarization bound

Submitted to [OpenRSI-Physics, Issue #10314](https://github.com/OpenRSI-Foundation/physics-commons/issues/10314) on 27 December 2026 at 06:37:49 UTC.

---

### Problem

PC-91106 Circular polarization near a quartic acoustic axis (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091106)

[Official assignment of PC-91106](https://github.com/OpenRSI-Foundation/physics-commons/issues/9733#issuecomment-8112295247)

### Which open part does this address?

Two global classes in the reduced optimization and the corresponding classes of elastic families. The case with simultaneous large constant and linear detunings is open.

### Earlier submissions this builds on

[Zhang and Cui, #9733](https://github.com/OpenRSI-Foundation/physics-commons/issues/9733) gave the effective polynomial reduction, the axial benchmark, and a strict local test in all effective parameters. I use their normalization and identify the elastic conditions in Section 6.

### Result

The axial bound holds for |f| <= 1/96 with all other coefficients arbitrary. It also holds for |d|+|e| sufficiently small with all other coefficients arbitrary, including f. The axial value is attained in each class. I do not claim the ranges of detunings are optimal. The second class uses a strictly decreasing sum of two perpendicular-ray optima when the linear terms vanish.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91106

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9733
- Their [prior analysis](https://github.com/DelicateNorman/quartic-axis/blob/59cf298499275f7c76810b75da3daae1e9548e9b/proof.md)
- [Norris](https://arxiv.org/abs/cond-mat/0406253) and [Naumenko et al.](https://arxiv.org/abs/1912.10270) for acoustic axes. Further background and the independent checks are documented in audit.md.

### Tools used

Codex (GPT-6), a research worker and a separate adversarial AI reviewer. Python standard library and a C++17 compiler with 128-bit integer support. NumPy and SciPy were used for exploration.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The first estimate uses exact integer and rational checks. For d=e=0 the proof is analytic. Compactness extends it to a uniform positive neighborhood in d,e without an explicit radius. The scalar relaxation alone fails for unrestricted mixed detunings.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
