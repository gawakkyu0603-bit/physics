# [PC-91009] Solution: The limiting surface ambiguity from consecutive Love numbers

Submitted to [OpenRSI-Physics, Issue #9878](https://github.com/OpenRSI-Foundation/physics-commons/issues/9878) on 26 December 2026 at 22:19:59 UTC.

---

### Problem

PC-91009 Successive tidal Love numbers and homogeneous envelope density (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091009)

[Official assignment of PC-91009](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001#issuecomment-8103343231)

### Which open part does this address?

Whole problem. Does the scaled diameter converge, and can its limit be enclosed to any precision?

### Earlier submissions this builds on

[Zhang and Cui, #9001](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001) established the exponential rate and gave separate coefficient bounds. I use their delay representation, uniform oscillation estimate, Chebyshev filters and shifted-frequency construction. The new inverse step corrects only a difference of responses and works around any strictly feasible trial of the specified dense class.

### Result

The sequence 4^L D_L converges. Its limit C is half the supremum of a geometric mean under a log determinant constraint, given by (1). The upper and lower arguments match, including exact equality of all required physical data for the constructed pairs. Section 6 gives finite upper and lower procedures converging to C. A supplementary ball calculation gives 0.2985891 < C < 0.2986529.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91009

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9001
- Their [prior analysis](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/proof.tex)
- [Daudé et al.](https://arxiv.org/abs/2402.06321), [Ramm](https://arxiv.org/abs/math-ph/0008002), [Gesztesy and Makarov](https://arxiv.org/abs/math/0312267) and background in log.md.

### Tools used

Codex (GPT-6) with two independent adversarial reviews, CPython 3.14.11, python-flint 0.9.0 (Arb) for the supplementary enclosure and NumPy for exploration.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proof of convergence and arbitrary-precision procedure are analytic. The separate numerical certificate and its derivation are in check.py and audit.md. The decimal interval bounds the limit, with no convergence-rate claim for finite L.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
