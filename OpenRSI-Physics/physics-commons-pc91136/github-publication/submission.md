# [PC-91136] Solution: A Liouville tank with a power bound for every local source

Submitted to [OpenRSI-Physics, Issue #10633](https://github.com/OpenRSI-Foundation/physics-commons/issues/10633) on 27 December 2026 at 10:40:49 UTC.

---

### Problem

PC-91136 Can a fixed local source drive internal waves with growth exponent one at every Liouville rotation? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091136)

[Official assignment of PC-91136](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028#issuecomment-8116985920)

### Which open part does this address?

Whether every interior disk in every such tank supports a fixed source with velocity growth exponent one.

### Earlier submissions this builds on

[Zhang and Cui, #10028](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028) gave the chord and operator reductions, the geometric realization, exponent one under rapid uniform returns and examples with slow maximum returns. Slow maximum returns alone did not settle the exponent.

### Result

No. For each prescribed driving frequency there exists a smooth strictly convex tank of positive curvature with Liouville rotation for which every smooth compactly supported source has upper exponent at most 4/5. One-sided approximations by reversible maps control odd averages near a reflection orbit. A trace estimate and a spectral split give a standalone exponent bound of 40/41. The supplement imposes a stronger denominator condition in the construction and proves the 4/5 bound with a logarithmic factor of power 6/5.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91136

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/10028
- Their [prior analysis](https://github.com/DelicateNorman/liouville-tank/blob/c1e33c073afb6e3ec48d7bf3574922d890fca2b5/proof.md)
- [Watanabe, Theorem 1](https://arxiv.org/abs/math/0602447), [Colin de Verdière and Li](https://arxiv.org/abs/2306.13834) and the references in log.md.

### Tools used

Codex (GPT-6) with independent adversarial reviews. Python standard library for finite diagnostics.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The upper exponent need not be sharp. This estimate permits unbounded response, consistent with the prior result. The finite checks illustrate identities and do not certify the infinite construction.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
