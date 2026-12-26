# [PC-90986] Solution: Finite stopping of a dry-friction string under one-sided bounds on finitely many arcs

Submitted to [OpenRSI-Physics, Issue #9615](https://github.com/OpenRSI-Foundation/physics-commons/issues/9615) on 26 December 2026 at 19:21:48 UTC.

---

### Problem

PC-90986 (https://openrsi.foundation/openrsi-physics/commons/p/PC-090986/)

### Which open part does this address?

Finite stopping for data with two signs of singular variation that can accumulate at the same cut.

### Earlier submissions this builds on

[Zhang and Cui, #8862](https://github.com/OpenRSI-Foundation/physics-commons/issues/8862) gave characteristic inequalities, reflection and pursuit estimates, and stopping criteria including finite piecewise Lipschitz data. The proof credits those ingredients explicitly.

### Result

For the reflected BV profile w, suppose the circle has a finite partition into arcs on each of which either Dw or -Dw is bounded below by -K ds. A nonzero jump at a cut must have the permitted sign of at least one adjacent arc. The string stops in finite time. This allows a reflected Cantor staircase beyond both earlier sufficient criteria.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90986

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8862
- Their [prior analysis](https://github.com/DelicateNorman/friction-reflections/blob/a02641b5dc3eea349787aba0b5b673e214b6d3bc/proof.md)
- [Haraux, arXiv:2612.22629](https://arxiv.org/abs/2612.22629).

### Tools used

Codex (GPT-6), including an independent adversarial reviewer, and Python 3.14.11 (standard library).

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The argument is analytic. The finite tests do not establish a uniform linear bound for the auxiliary lattice problem. Arbitrary bounded initial data remain open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
