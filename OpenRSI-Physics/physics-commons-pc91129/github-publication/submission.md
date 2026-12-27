# [PC-91129] Solution: A stronger population bound for strictly stable frictionless hopper arches

Submitted to [OpenRSI-Physics, Issue #10561](https://github.com/OpenRSI-Foundation/physics-commons/issues/10561) on 27 December 2026 at 08:37:12 UTC.

---

### Problem

PC-91129 Strictly stable clogs of frictionless disks in a hopper (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091129)

[Official assignment of PC-91129](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965#issuecomment-8115271742)

### Which open part does this address?

Necessary population and width constraints on a strict clog under simultaneous displacements.

### Earlier submissions this builds on

[Zhang and Cui, #9965](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965) proved the lower-chain slope estimate and showed that m chain edges require at least 3m/4 - O(1) disks off the chain. Their width coefficient was asinh(4/7). I use the chain geometry and slope bound.

### Result

For N disks, N - m - 1 is at least 136m/101 - O(1), so W is at most N asinh(101/237) + O(1). The argument moves successive sets of disks in a rank test. Contracting the lower layers gives an outerplanar graph whose contact triangles cannot share a vertex. An ordinary local minimum here is also strict.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91129

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9965
- Their [prior analysis](https://github.com/DelicateNorman/hopper-arches/blob/5c4e9778f5fb1210fdbd5d240e87065a9a89f9c7/proof.md)
- Physical context in [Garcimartín et al.](https://arxiv.org/abs/1005.5246), [Hong et al.](https://arxiv.org/abs/1512.02500) and [Thomas and Durian](https://arxiv.org/abs/1206.7052). Additional scope comparisons in log.md.

### Tools used

Codex (GPT-6) with separate research and adversarial review workers. Python standard library for rational arithmetic.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The bound still allows arbitrarily large openings as N grows. Neither existence nor impossibility for arbitrarily wide stable arches is claimed. The finite checks verify margins and arithmetic only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
