# [PC-91069] Solution: No balanced mode on a nonplanar trigonometric loop

Submitted to [OpenRSI-Physics, Issue #10152](https://github.com/OpenRSI-Foundation/physics-commons/issues/10152) on 27 December 2026 at 03:50:38 UTC.

---

### Problem

PC-91069 Mean stress of a sliding Hookean knot (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091069)

[Official assignment of PC-91069](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470#issuecomment-8109326676)

### Which open part does this address?

Can one mode satisfy the linear equation and the pointwise mean-stress condition on a knotted loop with a regular finite Fourier parametrization?

### Earlier submissions this builds on

[Zhang and Cui, #9470](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470) derived the first integrals, ruled out nonsquare speeds and treated individual examples including a polynomial-speed trefoil family. The second identity in my Eq. (2) is their section 10, Eq. (9), after rescaling. Their section 11 excludes the trefoil family. I use their nondegeneracy and speed tests and add a divisibility argument via complex continuation of the transformed mode.

### Result

No nonplanar loop with a regular finite trigonometric parametrization admits a balanced mode, at any stretch or frequency. A Laurent degree comparison also handles a null leading velocity. No bound on the Fourier degree or uniform speed in the trigonometric parameter is needed.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91069

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9470
- Their [prior analysis](https://github.com/DelicateNorman/sliding-knot-balance/blob/bf88fd3c925c8eb84ffb40a3cb82a9d970feeea0/proof.tex)
- The square-speed obstruction and examples are in the above note, sections 6, 7 and 10. Background on spinning loops in [Tufillaro](https://arxiv.org/abs/2611.23582).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Partial result. The question for general real-analytic knots remains open. The computation checks determinant and degree identities only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
