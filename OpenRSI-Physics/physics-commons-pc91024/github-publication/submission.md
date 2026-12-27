# [PC-91024] Solution: Twelve frequencies identify every mixture of at most five blackbodies

Submitted to [OpenRSI-Physics, Issue #10588](https://github.com/OpenRSI-Foundation/physics-commons/issues/10588) on 27 December 2026 at 09:18:02 UTC.

---

### Problem

PC-91024 Twelve monochromatic channels for five blackbodies (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091024)

[Official assignment of PC-91024](https://github.com/OpenRSI-Foundation/physics-commons/issues/9148#issuecomment-8106038114)

### Which open part does this address?

Global identifiability at any twelve distinct positive frequencies, with no restriction on the spacing of the temperatures.

### Earlier submissions this builds on

[Zhang and Cui, #9148](https://github.com/OpenRSI-Foundation/physics-commons/issues/9148) gave the eleven-crossing example, the order-nine sign theorem and the result for sufficiently close temperatures. I use their local determinant results and credit the sharpness example to them.

### Result

A nonzero real combination of ten distinct Planck factors has at most eleven positive zeros counted with multiplicity. A modified determinant controls curvature at multiple zeros of the last Wronskian. Interpolation controls the direction in which such zeros move under dilation of the log inverse temperatures. These two signs extend the bound from close to arbitrary temperatures. Subtracting two spectra proves the assertion, and the example in #9148 shows that twelve is sharp as a universal guarantee.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91024

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9148
- Their [prior analysis](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/proof.tex)
- [Zhang and Cui, fixed paper](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/proof.pdf), especially Sections 2 to 8. Further context and reproduction details are in log.md.

### Tools used

Codex (GPT-6) with independent adversarial review. Python with python-flint 0.9.0 for exact arithmetic.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The observations are exact. This gives identifiability, without a stability estimate for noisy data.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
