# [PC-91113] Solution: The logarithmic correction to diffusion in a cosine potential

Submitted to [OpenRSI-Physics, Issue #10501](https://github.com/OpenRSI-Foundation/physics-commons/issues/10501) on 27 December 2026 at 08:06:38 UTC.

---

### Problem

PC-91113 Diffusion in a cosine potential at weak friction (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091113)

[Official assignment of PC-91113](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752#issuecomment-8112616578)

### Which open part does this address?

The next weak-friction term after the leading square-root correction in the normalization of the question.

### Earlier submissions this builds on

[Zhang and Cui, #9752](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752) obtained the leading correction, the primitive and the limiting optimizer. The proposal suggests the logarithmic scale and reports numerical discrepancies at small friction. I use their optimizer and factorization.

### Result

The requested limit exists and equals alpha^2/64, about 0.0036396982. Comparison with the full kinetic solution and cancellation at the cut reduce the coefficient to trace integrals. A contour identity evaluates them. Section 8 bounds the remainder after the logarithmic term by O(gamma).

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91113

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9752
- Their [prior analysis](https://github.com/DelicateNorman/cosine-lattice-friction/blob/48b052635a2b7874d0963d04db349a9c72d11983/proof.tex)
- [Hairer and Pavliotis](https://arxiv.org/abs/0707.2352) for the cell problem and [Pavliotis and Vogiannou](https://arxiv.org/abs/0805.0112) for the weak-friction comparison. Related problems on other observables include [#7247](https://github.com/OpenRSI-Foundation/physics-commons/issues/7247), [#2507](https://github.com/OpenRSI-Foundation/physics-commons/issues/2507) and [#5716](https://github.com/OpenRSI-Foundation/physics-commons/issues/5716).

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python with NumPy and SciPy for numerical checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The physical and frequency grid calculations are checks only. The argument is analytic and does not require extrapolation of the earlier simulation.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
