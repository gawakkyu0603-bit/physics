# [PC-90985] Solution: The four-spot bound for every source radius at least twice the stellar radius

Submitted to [OpenRSI-Physics, Issue #9614](https://github.com/OpenRSI-Foundation/physics-commons/issues/9614) on 26 December 2026 at 19:21:25 UTC.

---

### Problem

PC-90985 (https://openrsi.foundation/openrsi-physics/commons/p/PC-090985/)

### Which open part does this address?

Global optimality and uniqueness of the alternating square for source radii 2 <= R < 4096, including R = 2.5.

### Earlier submissions this builds on

[Zhang and Cui, #8851](https://github.com/OpenRSI-Foundation/physics-commons/issues/8851) gave the sparse reduction, the circle and diameter comparisons, the exact large-radius theorem with uniqueness for R >= 4096, and an enclosure of the square value at R = 2.5.

### Result

For every R >= 2 the maximum is the square value. Equality among all admissible real signed Borel measures requires the alternating square up to rotation and polarity. A chord estimate controls the five-point case. A finite integer certificate verifies 714420 coefficients on each of two boxes and an analytic estimate controls the tail.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90985

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8851
- Their [prior analysis](https://github.com/DelicateNorman/zero-dipole/blob/b173f089783e0c4122447ae1d9b35161c53bf461/proof.md)
- [Yeates](https://doi.org/10.1093/mnras/stag2221) and [Kalmykov, Nagy and Totik](https://sat.net.technion.ac.il/files/2021/04/19.pdf).

### Tools used

Codex (GPT-6), including an independent adversarial reviewer, and Python 3.14.11 with NumPy 2.4.2 for exact integer arrays.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The interval 1 < R < 2 remains open. The numerical enclosure at R = 2.5 belongs to the proposal. The new conclusion there is its global optimality with uniqueness.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
