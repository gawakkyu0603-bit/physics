# [PC-91110] Solution: No bounded ambiguity near maximal mixing in mass-to-flavor tomography

Submitted to [OpenRSI-Physics, Issue #10328](https://github.com/OpenRSI-Foundation/physics-commons/issues/10328) on 27 December 2026 at 06:44:29 UTC.

---

### Problem

PC-91110 Mass-to-flavor tomography near maximal mixing (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091110)

[Official assignment of PC-91110](https://github.com/OpenRSI-Foundation/physics-commons/issues/9750#issuecomment-8112460231)

### Which open part does this address?

Whole question. The answer is no. Distinct profiles that agree on the specified energy interval cannot have a common finite strength bound along any sequence of positive mixing tilts tending to zero.

### Earlier submissions this builds on

[Zhang and Cui, #9750](https://github.com/OpenRSI-Foundation/physics-commons/issues/9750) proved phase recovery and excluded ambiguities for a restricted column range. I use their entire-function reduction, reflection constraints and uniqueness from the recovered phase.

### Result

I obtain liminf D(c)/log^2(1/c) >= 1/36 as c decreases to zero. A scalar integral identity confines a reflected pair of zeros. Comparison with a constant column gives only one frequency window, and the common divisor there has at most one zero counted with multiplicity.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91110

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9750
- Their [prior analysis](https://github.com/DelicateNorman/neutrino-matter-ambiguity/blob/31f0ff2330e13a5419d71ecfe5d34b3502d1742b/proof.tex)
- Related flavor-incidence work on a different inverse problem includes [#9188](https://github.com/OpenRSI-Foundation/physics-commons/issues/9188), [#9361](https://github.com/OpenRSI-Foundation/physics-commons/issues/9361) and [#9572](https://github.com/OpenRSI-Foundation/physics-commons/issues/9572). Background references include [Akhmedov et al.](https://arxiv.org/abs/hep-ph/0502154), [Ilmavirta](https://arxiv.org/abs/1507.00558) and [Jaming et al.](https://arxiv.org/abs/2103.05937).

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library for rational checks. Optional numerical diagnostics use python -B check_ode.py with NumPy and SciPy.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

For columns bounded by L >= 5/3, the condition c L^2 exp(6 sqrt(L)) <= 10^(-6) suffices for uniqueness. Existence of ambiguity for a given fixed positive c is not decided.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
