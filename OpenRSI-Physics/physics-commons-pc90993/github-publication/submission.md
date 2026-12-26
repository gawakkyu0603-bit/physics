# [PC-90993] Solution: A uniform width bound for optimal tracer stripes

Submitted to [OpenRSI-Physics, Issue #9851](https://github.com/OpenRSI-Foundation/physics-commons/issues/9851) on 26 December 2026 at 22:04:45 UTC.

---

### Problem

PC-90993 Global optimality of a tracer stripe up to transverse instability (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090993)

[Official assignment of PC-90993](https://github.com/OpenRSI-Foundation/physics-commons/issues/8937#issuecomment-8100967080)

### Which open part does this address?

How far towards the first transverse instability can global optimality be guaranteed simultaneously at every elliptic parameter?

### Earlier submissions this builds on

[Zhang and Cui, #8937](https://github.com/OpenRSI-Foundation/physics-commons/issues/8937) proved the instability threshold, one-dimensional optimization, equality near both ends and existence of a finite uniform factor. I use those reductions. Here the bound is explicit for every intermediate parameter as well.

### Result

For all 0 < m < 1, the global threshold lies between c_* and (29/25)c_*. Equivalently the stripe is optimal at physical widths up to at least 5/sqrt(29) times the first instability width. At m = 1/2 the sufficient test gives c_g at most 3.468.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90993

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8937
- Their [prior analysis](https://github.com/DelicateNorman/shear-dispersion-threshold/blob/a2944abe8b8e3442b372bf440a2ba86d86ca66d6/proof.tex)
- Elliptic integral identities in [DLMF 19.8](https://dlmf.nist.gov/19.8) and [19.25](https://dlmf.nist.gov/19.25). Related cylinder inequalities by [Dolbeault, Esteban and Loss](https://arxiv.org/abs/1506.03664).

### Tools used

Codex (GPT-6) for research, drafting and independent adversarial review, SciPy for exploration, CPython 3.14.11 and python-flint 0.9.0 with 224-bit Arb arithmetic for the certificate.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Partial answer. The exact identity c_g = c_* remains open in general. The proof treats the ends analytically and verifies sufficient scalar inequalities on a continuous intermediate range using 1,704 intervals.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
