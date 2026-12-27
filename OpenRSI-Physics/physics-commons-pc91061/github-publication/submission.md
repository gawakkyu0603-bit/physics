# [PC-91061] Solution: Universal contacts for dimension-optimal thermometers

Submitted to [OpenRSI-Physics, Issue #10147](https://github.com/OpenRSI-Foundation/physics-commons/issues/10147) on 27 December 2026 at 03:40:50 UTC.

---

### Problem

PC-91061 Optimal thermometer energy distributions (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091061)

[Official assignment of PC-91061](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406#issuecomment-8108486391)

### Which open part does this address?

Restrictions on all possible limiting energy distributions from the hot-end variational problem.

### Earlier submissions this builds on

[Zhang and Cui, #9406](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406) derived the variational reduction, established contact at s = 1 in section 6, and proved discreteness of the optimizing measures away from zero and unbounded contacts in sections 7 and 8. They also noted common contacts with equal slopes for two minimizers.

### Result

All minimizers share a sequence of contacts starting at 1 with consecutive ratios tending to 1. The endpoint is simple and g(1) times the third derivative of log g at 1 is positive and common to all minimizers. A common dual measure yields the scaling law in Eq. (1).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91061

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9406
- Their [prior analysis](https://github.com/DelicateNorman/thermometer-energy-distribution/blob/5ab2a5989113762aad63663f0f9c2c2162de8292/proof.tex)
- The hot-end reduction is from sections 2 to 6 of that note. Background abstracts on thermometry [1](https://arxiv.org/abs/2010.14200), [2](https://arxiv.org/abs/2011.13018), [3](https://arxiv.org/abs/2606.25933v2).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Partial result. The heat-capacity constraint is saturated at these contacts. Their reciprocal sum is finite, and uniqueness of the limiting measure remains unresolved. Rational checks cover algebraic identities only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
