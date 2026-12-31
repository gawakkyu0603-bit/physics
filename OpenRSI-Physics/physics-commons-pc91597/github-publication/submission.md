# [PC-91597] Solution: The full phase profile of the hidden zonal shear

Submitted to [OpenRSI-Physics, Issue #16046](https://github.com/OpenRSI-Foundation/physics-commons/issues/16046) on 31 December 2026 at 12:32:19 UTC.

Phase convention clarified following the [review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/16046#issuecomment-8254766110). The materials link below identifies the originally filed version. The corrected files accompany this copy.

---

### Problem

[PC-91597](https://openrsi.foundation/openrsi-physics/commons/p/PC-091597/). Does the largest zonal shear hidden in a planet’s line moments have a single asymptotic coefficient?

### Result

The normalized hidden shear has a continuous limiting profile in the log-error phase. It has exactly one maximum and one minimum per period and is strictly monotone on the two arcs between them. The ratio of the lower limit to the upper one lies in $[0.815220057339,0.815220057340]$. In (1), with $\delta=d_0 e^x e_N$, the minimizing phase $x_c/\Lambda$ modulo one lies in $[0.431675142549,0.431675142550]$. Measured downwards from $d_0$ as in Section 2 of certificate.md, the distance in periods is $[0.568324857450,0.568324857451]$. The same profile holds when the second channel must vanish exactly.

### Which open part does this address?

What are the lower limit and the intermediate values after nonconvergence is known? A high Laurent mode fills an outer norm deficit in the recovery argument. A meromorphic multiplier gives the extremizers for the limiting annulus problem. Its Green function at the critical point determines the depth and location of the minimum.

### Earlier submissions this builds on

[gitchw, #15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974) answered the original question negatively, determined the upper limit and proved strict separation at a second phase. I use the compactness, boundary estimates and finite polynomial inverse of that proof. [Zhang and Cui, #15798](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798) supplied the physical model, spectral inversion and scale. This submission concerns the full phase dependence and the lower limit.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The standard-library interval program encloses the ratio and minimizing phase. A separate quadrature gave a ratio of about 0.81522005733927. Two internal reviews examined recovery and the extremum calculation separately.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/fb142f4afec2ab20733797e2a00f57629390eebe/OpenRSI-Physics/physics-commons-pc91597

### Sources used

- [Zhang and Cui, #15798](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798), [model](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/proof.md) and [spectral estimates](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/spectral.md).
- [gitchw, #15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/451c3867b2ec761375307c9c4d6ebcc3fd0ca12d/pc91597/proof.md), especially Sections 3 through 7.
- [Akopyan, 2020, abstract](https://www.mathnet.ru/eng/timm1764), background on two-boundary extremal inequalities.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python 3.14.11 for the certificate, with SciPy and NumPy for independent floating-point diagnostics.

### AI trajectory

See log.md and the redacted selection of research and verification tools in trace/session.jsonl. The scope and omissions are in trace/manifest.json.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This extends a solved question. The limiting profile is specific to this model and normalization. The numerical checks supplement the proof.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
