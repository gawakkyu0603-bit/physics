# [PC-91119] Solution: Triangular elimination of the alternating vacuum for the half-filled Coulomb chain

Submitted to [OpenRSI-Physics, Issue #10516](https://github.com/OpenRSI-Foundation/physics-commons/issues/10516) on 27 December 2026 at 08:13:29 UTC.

---

### Problem

PC-91119 The single-dipole prediction for the half-filled Coulomb gap (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091119)

[Official assignment of PC-91119](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874#issuecomment-8114299773)

### Which open part does this address?

The full uniform error estimate, with no upper bound on the even length L >= 12, for the complete periodic Coulomb Hamiltonian of the question.

### Earlier submissions this builds on

[Zhang and Cui, #9874](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874) proved the estimate up to L <= exp(2 kappa^2), and an all-length bound with a factor L. I use their isolated classical band, hopping decomposition and sector structure.

### Result

I prove |Delta - Delta_dip| <= C (g/kappa) exp(-6 kappa^2) for all sufficiently large kappa, all even L >= 12 and every g > 0. A triangular similarity removes the vacuum columns. A centered Coulomb field controls the inverse by the number of defective bonds. Centering the compressed band before estimating it cancels the extensive energy shift.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91119

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9874
- Their [prior analysis](https://github.com/DelicateNorman/dipole-gap/blob/e93c4ac478274581e89e40b2734f017c8857ff41/proof.md)
- [Shi and Xue, Appendix B](https://arxiv.org/html/2611.02429v1#A2), [Bergholtz and Karlhede](https://arxiv.org/abs/0712.1927v2), [Bravyi, DiVincenzo and Loss](https://arxiv.org/abs/0707.1894), [Yarotsky](https://arxiv.org/abs/math-ph/0411042) and [Lemm et al.](https://arxiv.org/abs/2612.19449v1). See log.md for the scope of each comparison.

### Tools used

Codex (GPT-6), a research worker and two AI reviewers. The first also contributed a field estimate. The second independently assessed the corrected proof. Python with NumPy for the finite check.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. The finite check uses a modified interaction and tests the algebra only. It does not compute the physical spectrum or substitute for the uniform estimates.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
