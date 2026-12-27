# [PC-91125] Solution: Exponential rates and attainable pressure profiles at the logarithmic horizon

Submitted to [OpenRSI-Physics, Issue #10532](https://github.com/OpenRSI-Foundation/physics-commons/issues/10532) on 27 December 2026 at 08:15:51 UTC.

---

### Problem

PC-91125 Plasma pressure at the logarithmic horizon (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091125)

[Official assignment of PC-91125](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764#issuecomment-8114465517)

### Which open part does this address?

Necessary constraints on general pressure limits and a matching construction for a restricted density class.

### Earlier submissions this builds on

[Zhang and Cui, #9764](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764) proved exact identification, the sublogarithmic recovery range and two-sided bounds at the logarithmic scale. I use their moment estimates and local convolution inverse.

### Result

I obtain the necessary exponential rate 2/pi for the moment residual of every limiting profile. An exponential envelope improves this rate. For densities given by a near-unit exponential tilt times a rescaled function of sufficiently small total variation, I characterize all critical profiles at the sharp conditional rate 2/K(1/2), about 1.18641529, where K uses the modulus convention. The recovery proof is in recovery.md.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91125

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9764
- Their [prior analysis](https://github.com/DelicateNorman/filtration-horizon/blob/b47449ee5957edd682681c918ec4ab062e681310/proof.md)
- [Brown and Grabovsky](https://arxiv.org/abs/2401.15178) on extrapolation of completely monotone functions. The present data are ratios of moments.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python with NumPy 2.4.2 and SciPy 1.17.1 for numerical checks and rational arithmetic for the constant.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The existence and value of the unrestricted worst-case limit remain open. The small-variation assumption in the characterization is essential to the present argument.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
