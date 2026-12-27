# [PC-91021] Solution: A finite height reduction and a three-dimensional exclusion for two string dampers

Submitted to [OpenRSI-Physics, Issue #10589](https://github.com/OpenRSI-Foundation/physics-commons/issues/10589) on 27 December 2026 at 09:18:16 UTC.

---

### Problem

PC-91021 Two viscous dampers on a fixed string (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091021)

[Official assignment of PC-91021](https://github.com/OpenRSI-Foundation/physics-commons/issues/8965#issuecomment-8106028577)

### Which open part does this address?

Can a slab lattice exploit the nonconvex obstruction design from Sections 17 and 18 of the proposal?

### Earlier submissions this builds on

[Zhang and Cui, #8965](https://github.com/OpenRSI-Foundation/physics-commons/issues/8965) reduced the damping problem to lattice avoidance. At the specified design they excluded planar lattices at 3.79488 and showed why testing a single convex subset fails even at 3.81.

### Result

For x = z = 0.3395, y = 0.321 and A = 0.298, the open sublevel at 3.79488 times the open interval (-1,1) has critical determinant strictly greater than one. This excludes every three-dimensional slab lattice for that design. A general finite height lemma and two different convex subsets reduce the test to a certified subdivision through denominator 20.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91021

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8965
- Their [prior analysis](https://github.com/DelicateNorman/string-damping-band/blob/197e8313c6a1ef9a0762639709bc808eb4655e63/proof.tex)
- [Review request on #8965](https://github.com/OpenRSI-Foundation/physics-commons/issues/8965#issuecomment-8102017506) and [Kleinbock and Rao, Section 3](https://arxiv.org/abs/2107.10298v2).

### Tools used

Codex (GPT-6) with independent adversarial review. Python with python-flint, NumPy and Numba. Assertions must be enabled.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This settles the obstruction example at the stated level only. The global comparison over all designs is open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
