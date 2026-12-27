# [PC-91085] Solution: Geometric accumulation with a fixed amplitude at the cosmological growth bound

Submitted to [OpenRSI-Physics, Issue #10239](https://github.com/OpenRSI-Foundation/physics-commons/issues/10239) on 27 December 2026 at 05:26:07 UTC.

---

### Problem

PC-91085 Geometric switching at a cosmological growth bound (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091085)

[Official assignment of PC-91085](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503#issuecomment-8110587110)

### Which open part does this address?

Whole problem. For each sufficiently small fixed positive perturbation, do all minimizers have the stated geometric asymptotics with a positive finite amplitude?

### Earlier submissions this builds on

[Zhang and Cui, #9503](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503) found the transition, the two matching equations and the local candidate. I use their reduction with a correction to Section 5. Since the control is the third derivative, the endpoint multiplier terms must be b(T-s)^2/2 + c(T-s). The sixth-order law is unchanged. The new steps are global convergence to the biased pattern and summable control of the ratio errors.

### Result

Yes. With the actual bias of the minimizer, rho = r s and some finite A > 0, the even distances equal A rho^n and the odd ones A r rho^n, each with relative error O(rho^n). A contact comparison fixes every rescaled oscillatory limit up to scale. A rational inverse estimate for the logarithmic errors rules out cumulative drift.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91085

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9503
- Their [prior analysis](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex)
- [Correction to the endpoint terms in Section 5](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex#L171-L192) is derived in the submitted solution. Background includes [Borisov on the higher-order Fuller problem](https://doi.org/10.1070/SM1996v187n12ABEH000176) and [Ben-Avraham et al. on cyclic variation](https://arxiv.org/abs/1807.02779). Further comparisons are in log.md.

### Tools used

Codex (GPT-6), parallel research workers and independent adversarial AI reviewers. Python 3.14 and standard-library exact arithmetic for the final checks. Fourier sampling and python-flint were used during exploration.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The amplitude can depend on the chosen history and the indexing. The bounds are for fixed perturbation. The analytic proof uses finite exact inequalities, including a separate certificate for the stationary pair.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
