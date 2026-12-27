# [PC-91100] Solution: Sparse expansion of a quadratic-residue Fermi sea

Submitted to [OpenRSI-Physics, Issue #10303](https://github.com/OpenRSI-Foundation/physics-commons/issues/10303) on 27 December 2026 at 06:16:45 UTC.

---

### Problem

PC-91100 Density correlations in a finite-range fermion chain (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091100)

[Official assignment of PC-91100](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668#issuecomment-8111666418)

### Which open part does this address?

Whole question. The strict positivity of the scaled liminf fails.

### Earlier submissions this builds on

[Zhang and Cui, #9668](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668) gave the overlap lower bound and a reflected displacement of quadratic-residue cells with gap O(p^(-13/4)) on primes p = 4R - 1. I use their initial cells, reflection, overlap identity and grid harmonics.

### Result

The liminf of R^(13/4) (I_R - L_R) is zero. I move only about p^(2/3) reflected pairs of ends. A low additive energy selection, even and odd strip estimates and an edge estimate give gap O(p^(-10/3)) while retaining half filling and R arcs. Grid harmonics give a matching lower estimate for these examples.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91100

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. The full session is retained privately. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9668
- Their [prior analysis](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/proof.tex)
- [Zhang and Cui, development log](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/log.md), [Mertens and Bessenrodt](https://arxiv.org/abs/cond-mat/9707104), and the related but distinct entropy problem [#9153](https://github.com/OpenRSI-Foundation/physics-commons/issues/9153).

### Tools used

Codex (GPT-6), a research worker and a separate adversarial AI reviewer. The checks require only the Python standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This analytic disproof leaves the optimal rate for the minimum open. The finite checks are diagnostics.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
