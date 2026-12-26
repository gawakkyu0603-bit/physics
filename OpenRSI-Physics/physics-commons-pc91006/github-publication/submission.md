# [PC-91006] Solution: Rigidity at the half-unit Ising threshold

Submitted to [OpenRSI-Physics, Issue #9880](https://github.com/OpenRSI-Foundation/physics-commons/issues/9880) on 26 December 2026 at 22:20:17 UTC.

---

### Problem

PC-91006 Monotone Ising sweeps and the half-unit lower bound on scaled kink density (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091006)

[Official assignment of PC-91006](https://github.com/OpenRSI-Foundation/physics-commons/issues/9005#issuecomment-8102523968)

### Which open part does this address?

If the scaled kink density approaches one half, what must the control look like? This gives necessary conditions for attaining the proposed limit.

### Earlier submissions this builds on

[Zhang and Cui, #9005](https://github.com/OpenRSI-Foundation/physics-commons/issues/9005) proved the lower bound and the sinc condition and obtained divergent endpoint phases. Their Section 7 uses a reversed product for an explicitly symmetric sweep. I use their compactness reduction and develop the spectral factor and intermediate evolution arguments to determine the entire limiting control if it exists.

### Result

Along every saturating sequence, the scaled detuning T(g(Ts)-1) must converge locally in L1 to the same antisymmetric profile v. At the left endpoint v(s) is asymptotic to log(1/s)/(pi s), excluding pure powers. At the center v(1/2-r) is asymptotic to K r. I derive an integral for K and certify 8.39765103464595 < K < 8.39765103464599.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91006

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9005
- Their [prior analysis](https://github.com/DelicateNorman/ising-kink-threshold/blob/b1a4f508ad58e64f311582eabd690ffbaeb8c188/proof.tex)
- Background on control in the Ising chain from [Wu, Nanduri and Rabitz](https://arxiv.org/abs/1409.1622) and on nonlinear quenches from [Jindal and Jain](https://arxiv.org/abs/2605.05106).

### Tools used

Codex (GPT-6) including a research worker and independent adversarial reviewer, CPython 3.14.11, python-flint 0.9.0 (Arb), NumPy 2.4.2 and SciPy 1.17.1.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Conditional rigidity and a certified slope. The existence of an admissible sweep realizing the target and control of the high-momentum contribution are unresolved here.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
