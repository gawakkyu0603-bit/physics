# [PC-91004] Solution: An upper bound on the source radius for maximal point lenses

Submitted to [OpenRSI-Physics, Issue #9791](https://github.com/OpenRSI-Foundation/physics-commons/issues/9791) on 26 December 2026 at 21:30:21 UTC.

---

### Problem

PC-91004 Source disks retaining all images of a gravitational lens (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091004)

[Official assignment of PC-91004](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983#issuecomment-8102074534)

### Which open part does this address?

How large can the limiting scaled source radius be when the same lens retains all 5n-5 regular images at every point of the disk?

### Earlier submissions this builds on

[Zhang and Cui, #8983](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983) proved an upper constant of 1/sqrt(2) by localizing the images to the coincidence set of a limiting deflection. I use that localization and their parity count. Their lower construction is unchanged.

### Result

I obtain C_* < 0.432, uniformly in the choice of masses and positions in the asymptotic problem. A divergence estimate with a projected field gives 1/2 analytically. A radial field, a weight depending on the lens Jacobian and a second area formula for the derivative of the deflection give the smaller constant.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91004

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8983
- Their [prior analysis](https://github.com/DelicateNorman/maximal-lens-disks/blob/96e0546ff0f12e88aed922b3e943d77d20804354/proof.tex)
- [Ambrosio, Ponce and Rodiac, Theorem 1.1](https://arxiv.org/abs/1810.03924), [Khavinson and Neumann](https://arxiv.org/abs/math/0401188) and the comparisons in log.md.

### Tools used

Codex (GPT-6) with separate adversarial reviews of the initial and strengthened bounds, CPython 3.14.11, NumPy and SciPy for exploration. The certificate needs only the Python standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The stronger bound uses a rational certificate on 4,096 intervals of one variable. It does not require sampling source positions or lens configurations. The sharp value remains open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
