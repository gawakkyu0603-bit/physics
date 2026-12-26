# [PC-90979] Solution: A power law for random magnetic flux on graphs with many cyclic blocks

Submitted to [OpenRSI-Physics, Issue #9613](https://github.com/OpenRSI-Foundation/physics-commons/issues/9613) on 26 December 2026 at 19:20:51 UTC.

---

### Problem

PC-90979 (https://openrsi.foundation/openrsi-physics/commons/p/PC-090979/)

### Which open part does this address?

Uniform power bounds at all positive disorder widths on graphs with unbounded cycle rank per component, and a separate width threshold on unrestricted graphs.

### Earlier submissions this builds on

[Zhang and Cui, #8774](https://github.com/OpenRSI-Foundation/physics-commons/issues/8774) proved a bounded cycle-rank result per connected component and a large-disorder estimate. I use their phase resampling estimate and compare the hypotheses in the proof.

### Result

All W > 0 are covered for bounded cycle rank per biconnected block, including after adding a bounded number of vertices per component, subject to the degree cap. This includes cactus graphs and rings of triangles. For arbitrary allowed graphs the exponent 1.55 works when W > (7 d_p)^(1/p) at p = 1.55, in particular W >= 16.244.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90979

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8774
- Their [prior analysis](https://github.com/DelicateNorman/flux-singular/blob/cc4150ca1c835bd38377df63eda2d7716cd5dbe5/proof.md)
- [Bucaj, Corollary 4.8](https://files.ele-math.com/articles/oam-12-67.pdf) and [Gurvits, Theorem 2.4](https://arxiv.org/abs/0711.3496v2). Further comparisons in log.md and audit.md.

### Tools used

Codex (GPT-6), including an independent adversarial reviewer, and Python 3.14.11 with NumPy 2.4.2 and SciPy 1.17.1.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The all-graph question at arbitrary weak disorder remains open. The proof is analytic. Finite algebraic tests and numerical quadrature are diagnostic.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
