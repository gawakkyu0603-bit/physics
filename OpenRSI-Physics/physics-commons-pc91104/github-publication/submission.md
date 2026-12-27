# [PC-91104] Solution: The universal core threshold for collinear three-vortex scattering

Submitted to [OpenRSI-Physics, Issue #10310](https://github.com/OpenRSI-Foundation/physics-commons/issues/10310) on 27 December 2026 at 06:29:31 UTC.

---

### Problem

PC-91104 Universal core threshold for three-vortex scattering (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091104)

[Official assignment of PC-91104](https://github.com/OpenRSI-Foundation/physics-commons/issues/9725#issuecomment-8112291478)

### Which open part does this address?

Whole problem. I determine the smallest power for the entire allowed class of radial densities by a terminating procedure for certified upper and lower bounds.

### Earlier submissions this builds on

[Zhang and Cui, #9725](https://github.com/OpenRSI-Foundation/physics-commons/issues/9725) gave the shape and scale reductions, a binary diagnostic and a proposed bracket 0.6277 < q_* <= 14. I use their shape parameterization and the potential identities.

### Result

The threshold satisfies 0.62774388432182114186 < q_* < 0.62774388432182114187. Compactness and first variations show that a last contact forces an uncut stretched exponential. A strict crossing reduces the universal question to scalar shape tests with arbitrary precision. In particular all admissible cores at q=1 satisfy the inequality.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91104

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9725
- Their [prior analysis](https://github.com/DelicateNorman/vortex-core-threshold/blob/b2c36a782da2d19ad7b6497cf3bfefb8eca5ca48/proof.tex)
- [Gotoda and Sakajo](https://arxiv.org/abs/1705.00146), [Gotoda](https://arxiv.org/abs/2410.14973) and [Grotto and Viviani](https://arxiv.org/abs/2612.18314) for the vortex equations and related problems.

### Tools used

Codex (GPT-6), a research worker and a separate adversarial AI reviewer. Python with python-flint 0.9.0. To reproduce the finer interval in Section 6 also run python -B refine.py 1e-25.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic reduction with interval arithmetic for the explicit bracket. The optional refinement test returned rational bounds less than 10^(-25) apart. No uniqueness of the contact shape is claimed.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
