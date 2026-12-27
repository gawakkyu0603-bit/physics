# [PC-91116] Solution: Rare clusters and the second-order void law for capillary detuning

Submitted to [OpenRSI-Physics, Issue #10528](https://github.com/OpenRSI-Foundation/physics-commons/issues/10528) on 27 December 2026 at 08:15:13 UTC.

---

### Problem

PC-91116 Detuning statistics for capillary decay (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091116)

[Official assignment of PC-91116](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818#issuecomment-8113491174)

### Which open part does this address?

The quadratic term near zero width in subsequential limits, and the reverse order of limits. I keep the common uniform twist of the question.

### Earlier submissions this builds on

[Zhang and Cui, #9818](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818) gave the first two moment estimates, curvature bounds and void inequalities. I use their pair calculation and geometric estimates.

### Result

I prove a uniform count tail O_W(w^2/k^3) for k >= 2. Every subsequential void limit has quadratic coefficient between lambda^2/4 and lambda^2/2, with the upper endpoint exactly when the limiting lines almost surely have no triple concurrence. For 0 < w <= N^(-8000) I prove the Poisson expansion through order two with error O(w^2 N^(-1/2) log N), and a count at most 380 at every twist, for sufficiently large N.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91116

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9818
- Their [prior analysis](https://github.com/DelicateNorman/capillary-gaps/blob/8a48c33bc42ca0ffeffb2b169abd19dbe7e02bc5/proof.md)
- [Schlie, Section 4.2](https://arxiv.org/html/2611.16769v1#S4.SS2), [Colzani et al.](https://arxiv.org/abs/1807.06889), [Serre, Sections 3.3 and 3.6](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=38), [affine lattice mean values](https://arxiv.org/pdf/1911.04739#page=14). See log.md and the two supplements for details and further sources.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer who contributed refinements of the arithmetic estimate. Python standard library for checks. The review includes optional python-flint calculations.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The fixed positive width exponential law remains open. The affine lattice example tests the sufficiency of the limiting constraints. It is not a counterexample to the physical problem.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
