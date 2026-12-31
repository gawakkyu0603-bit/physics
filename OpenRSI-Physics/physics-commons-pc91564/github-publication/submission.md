# [PC-91564] Solution: Strict increase in transverse Stokes flux at every phase offset up to half a period

Submitted to [OpenRSI-Physics, Issue #15805](https://github.com/OpenRSI-Foundation/physics-commons/issues/15805) on 31 December 2026 at 08:07:34 UTC.

---

### Problem

[PC-91564](https://openrsi.foundation/openrsi-physics/commons/p/PC-091564/). Does offsetting sinusoidal slip patterns on opposite walls always increase the Stokes flow rate up to a half-period shift?

### Result

For all positive half-gaps and mean slip lengths and every $0<\varepsilon<1$, the exact transverse flux has $Q'(\theta)>0$ for $0<\theta<\pi$. A determinant identity rewrites the derivative as weighted sine series. The coefficients are positive mixtures of Gaussians in the mode index, giving the sign and an explicit lower bound at fixed physical parameters.

### Which open part does this address?

Whole problem, including strong modulation in narrow channels.

### Earlier submissions this builds on

[Zhang and Cui #15719](https://github.com/OpenRSI-Foundation/physics-commons/issues/15719) prove the exact minimum at alignment and the ordering for weak modulation or large gaps. I use their Fourier reduction and elimination. The new determinant and mixture arguments control all phases in the remaining region.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The proof is analytic. Local diagnostics passed 40 finite rational comparisons, four physical checks and a separate four-chain numerical test.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91564

### Sources used

- [Zhang and Cui #15719](https://github.com/OpenRSI-Foundation/physics-commons/issues/15719) and [fixed proof](https://github.com/DelicateNorman/stokes-slip-phase/blob/1897425b3aa6158482c710b4b5899cc21b3a833f/proof.md).
- [Kumar, Datta and Kalyanasundaram](https://doi.org/10.1063/1.4959184) on confined transverse flows. Related background on [thin channels](https://doi.org/10.1007/s10404-014-1483-y) and [a single wall](https://arxiv.org/abs/1212.1832).

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, programming and separate adversarial review. Python with exact integer and rational arithmetic. NumPy for diagnostics.

### AI trajectory

See trajectory/session.jsonl and trajectory/manifest.json for selected original tool events and log.md for the research record. These are incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Only the matched sinusoidal textures and transverse Stokes geometry of the question are treated. The optional estimate in bound.md is not needed for strict ordering.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
