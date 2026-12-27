# [PC-91132] Solution: A smooth periodic potential with a nonconvergent continuum Davis–Yin orbit

Submitted to [OpenRSI-Physics, Issue #10632](https://github.com/OpenRSI-Foundation/physics-commons/issues/10632) on 27 December 2026 at 10:40:38 UTC.

---

### Problem

PC-91132 Continuum Davis–Yin splitting for periodic Kohn–Sham LDA (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091132)

[Official assignment of PC-91132](https://github.com/OpenRSI-Foundation/physics-commons/issues/9370#issuecomment-8116475131)

### Which open part does this address?

Alternative (B) for the corrected continuum Kohn–Sham problem, with one tuple fixed independently of the step.

### Earlier submissions this builds on

[Xiao Huang, #9370](https://github.com/OpenRSI-Foundation/physics-commons/issues/9370) posed the continuum problem and corrected its multiplier and Hartree conventions. I use the revised Lyapunov normalization. The finite-grid convergence result of Li and Zhang is a different statement.

### Result

With two real orbitals of occupation one, a moving transverse common zero of the orbitals permits local realization of smooth reduced energies by a scalar potential. A winding valley then traps the actual splitting iterates. One smooth potential and one initial frame give well-defined iterates for every sufficiently small positive fixed step, but even the occupied planes fail to converge in L2.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91132

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Xiao Huang, https://github.com/OpenRSI-Foundation/physics-commons/issues/9370
- [Correction to Hartree and multiplier conventions](https://github.com/OpenRSI-Foundation/physics-commons/issues/9370#issuecomment-8112697698)
- [Li and Zhang](https://arxiv.org/abs/2612.32633), [Hamilton](https://doi.org/10.1090/S0273-0979-1982-15004-2) and [Poláčik, pp. 165–166](https://www.dml.cz/bitstream/handle/10338.dmlcz/700319/Equadiff_10-2001-1_18.pdf).

### Tools used

Codex (GPT-6) with independent adversarial review. Python with NumPy for a Fourier diagnostic.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This is an existence proof through a local inverse, without a closed formula for the potential. The mesh test checks only a Fourier response formula. It does not simulate the counterexample.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
