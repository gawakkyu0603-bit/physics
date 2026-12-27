# [PC-91123] Solution: Strict decrease of the inclination instability density near evection

Submitted to [OpenRSI-Physics, Issue #10521](https://github.com/OpenRSI-Foundation/physics-commons/issues/10521) on 27 December 2026 at 08:14:10 UTC.

---

### Problem

PC-91123 Inclination instability windows near evection (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091123)

[Official assignment of PC-91123](https://github.com/OpenRSI-Foundation/physics-commons/issues/9718#issuecomment-8114461508)

### Which open part does this address?

Monotonicity across the whole range of positive precession strengths in the limiting model.

### Earlier submissions this builds on

[Zhang and Cui, #9718](https://github.com/OpenRSI-Foundation/physics-commons/issues/9718) established the limiting density, the scattering formula, the branch duality and endpoint estimates. I use their reduction to the column product.

### Result

I prove P(a)>0 and P prime(a)<0 for every a>0. The monodromy around two singularities yields a connection formula. A positive integral operator of norm at most 1/8 controls both the connection and its derivative.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91123

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9718
- Their [prior analysis](https://github.com/DelicateNorman/evection-inclination/blob/975e1df8877465962737799252e6a1d8c8ef7625/proof.tex)
- Related models include [Martínez and Samà](https://www.maia.ub.es/dsg/2007/0718martinez.pdf) and [Bhaskar, Li and Lin](https://arxiv.org/abs/2204.07282). See log.md for the scope comparison.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python 3.10 or later with the standard library for the rational check.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proof concerns the exact limiting equations in the question. Rational bounds at a=1 are a consistency check only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
