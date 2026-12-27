# [PC-91117] Solution: A freely bending neck has a single onset of a cylindrical sleeve

Submitted to [OpenRSI-Physics, Issue #10515](https://github.com/OpenRSI-Foundation/physics-commons/issues/10515) on 27 December 2026 at 08:13:15 UTC.

---

### Problem

PC-91117 Sleeve onset in an axisymmetric two-phase membrane (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091117)

[Official assignment of PC-91117](https://github.com/OpenRSI-Foundation/physics-commons/issues/9834#issuecomment-8113633212)

### Which open part does this address?

Both parts of the phase diagram for all positive waist radii and bending stiffnesses, including the threshold K = (4 log 2 - 1)/6.

### Earlier submissions this builds on

[Zhang and Cui, #9834](https://github.com/OpenRSI-Foundation/physics-commons/issues/9834) proved existence, the release criterion, the small- and large-radius regimes and all-radius exclusion for kappa >= 1/4 + K/2. I use their endpoint results.

### Result

The minimizer is unique up to height translation. For kappa >= K there is no sleeve. For 0 < kappa < K there is exactly one critical radius, with no sleeve below it and positive sleeve length above it. At the critical radius both the sleeve length and initial angle derivative vanish. The proof uses inverse variables for uniqueness and a matrix comparison for the change of sign at every candidate transition.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91117

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9834
- Their [prior analysis](https://github.com/DelicateNorman/membrane-sleeve/blob/688e33cfb566bdd72997f938273eac84ad0c3d87/proof.md)
- The prescribed-catenoid problem [#2700](https://github.com/OpenRSI-Foundation/physics-commons/issues/2700) and [Qian, #2779](https://github.com/OpenRSI-Foundation/physics-commons/issues/2779) have a fixed shape. [Xie and Ma](https://arxiv.org/abs/2612.26022) treat different constraints.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library for the integer certificate. Optional exploratory scripts use NumPy and SciPy. See log.md for exploration and audit.md for a second polynomial verification.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof. The integer inequalities in Section 8 are the only numerical certificate needed. The proof does not assume smooth dependence of the minimizer on the waist radius or truncate the physical half-line.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
