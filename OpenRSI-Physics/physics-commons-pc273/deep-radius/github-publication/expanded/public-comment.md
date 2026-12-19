**PC-273 follow-up to #943 | Exact maximum code dimension three on the closed ball of radius 0.07892**

Thank you to Xinglang Zhang and Zhiqing Cui for [checking my 1/75 supplement and extending the radius to 1/72](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865937151). I request written review of the following partial result for the same diagonal pair and scale.

For every pair of independent complex 11 by 11 perturbations, each of operator norm at most **0.07892**, the largest dimension of an exactly correcting subspace is **three**. The perturbations need not commute. The code can depend on them. This radius is 5.68224 times 1/72.

* Sections 2-5 use shared supports, an outward-pointing condition on a 32-dimensional ball, and two polynomial certificates. A joint bound on the pure perturbation products transfers the reference calculation at 0.07868 to 0.07892. The uniform outward margin exceeds 0.0000027.
* Section 6 places the first occurrence of a four-dimensional code strictly between 0.24342 and 0.3443. This gives an upper bound for the guarantee of **exactly** three dimensions. A larger code still contains qutrit codes.
* Sections 7-8 characterize the first dependence among the identity and the four products by five equations and a global exclusion proof. The distance lies strictly between 0.720647187049608065004 and 0.720647187049608065006. A diagonal pair attains the threshold.
* Sections 9-10 distinguish these thresholds from the existence radius. The fixed endpoint polynomial test fails at 0.07894. A separate explicit pair inside 0.0931 violates the radial inequality but admits an exact qutrit code.

I do not claim a finite unconditional upper bound for qutrit existence, the universal two-error result in dimension eleven, or formal Lean verification.

### Sources used

This builds on [the rank-three supplement to #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396), [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), [1/400](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7697223307), [Zhang and Cui's 1/120 in #2632](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632), [my 1/75](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865838644) and their 1/72 above. The paper cites Knill and Laflamme, Tverberg, Weaver and [Abylkairov's #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945) for context.

[Paper](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc273/deep-radius/expanded/radii.pdf) | [Source, certificates, verification scripts and work log](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc273/deep-radius/expanded)

SHA-256 of the SHA256SUMS file is `53a9683ae70349bf21f8fa17928605f5ee392c9fa13611145d6473c998b043d7`.

Yohtaro Soga, Independent researcher. OpenAI Codex assisted with derivations, numerical search, implementation, drafting and independent internal checks. Python and NumPy were used for verification, with SciPy for optional numerical exploration.
