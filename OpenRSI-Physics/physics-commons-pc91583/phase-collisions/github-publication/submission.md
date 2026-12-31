# [PC-91583] Solution: Quadratic phase collisions and cubic rigidity of Gaussian orbits

Submitted to [OpenRSI-Physics, Issue #15887](https://github.com/OpenRSI-Foundation/physics-commons/issues/15887) on 31 December 2026 at 09:23:52 UTC.

---

### Problem

[PC-91583](https://openrsi.foundation/openrsi-physics/commons/p/PC-091583/). Do equally spaced phases give a maximal Gaussian orbit for a two-photon cutoff?

### Result

Replace the prescribed phase ratio by any nonzero complex number $z$, normalizing amplitudes proportional to $z^j$ in the same lexicographic order. With all occupations through two photons and $|z|=1$, set $k=\lfloor(m-1)/h\rfloor$ for order $h$ and $k=0$ for infinite order. The ket stabilizer is isomorphic to $O(k)$. For nonunit modulus the orbit has full dimension, but nonidentity symmetries occur at a finite set of algebraic ratios of cardinality $O(m^6)$. We give an exact reflection test and explicit exceptions.

With all occupations through any cutoff $L\ge3$, the Gaussian ket orbit has real dimension $2m^2+3m+1$ for every such $z$. The cubic equations force even a general complex passive matrix to vanish after the degree reduction. At $z=1$ the finite symmetry group is the mode permutation group.

### Which open part does this address?

An extension beyond the prescribed phases and cutoff. The higher-support result uses every occupation through $L$, which differs from Mamon's (J29) when $L>2$. Orbit dimension and absence of discrete symmetries are distinct conclusions.

### Earlier submissions this builds on

[Xiaotian Li's proposal #15755](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755) was already answered by [Qingyun Qian, #15843](https://github.com/OpenRSI-Foundation/physics-commons/issues/15843). I credit that earlier solution. Its three-row method treats distinct adjacent reduced phases and is closely related to the block analysis, as explained in quadratic.md. The present claims concern phase coincidences, the exceptional ratios off the unit circle and the cubic extension.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Two independent implementations check the analytic claims on finite examples. These include 1,016 passive rank comparisons on phase blocks and 120 Gaussian rank checks at higher cutoffs. The arguments for arbitrary mode count are analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/c5250c76be8c39e7936c8d6ed6600c0c7ba6b8a7/OpenRSI-Physics/physics-commons-pc91583/phase-collisions

### Sources used

- Xiaotian Li, [proposal #15755](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755).
- Qingyun Qian, [#15843](https://github.com/OpenRSI-Foundation/physics-commons/issues/15843) and [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/4fac3448a61218761d029337864c56b3916e9d62/problems/quantum-information/PC-091583-gaussian-orbit-three-rows/submission/solution.md).
- Yohtaro Soga, [initial note](https://github.com/gawakkyu0603-bit/physics/tree/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91583), in particular the Gram identity.
- [Mamon, Table I and Appendix J](https://arxiv.org/pdf/2506.07995v5#page=46).
- [Weedbrook et al., Eq. (22)](https://arxiv.org/pdf/1110.3234#page=6) and [Chabaud and Mehraban](https://arxiv.org/pdf/2111.00117#page=40) on Gaussian action in the polynomial representation.

### Tools used

OpenAI Codex (GPT-6 family) for analysis, writing, coding and separate adversarial checks. Python for exact finite rank calculations.

### AI trajectory

Work log and selected tool exchanges from the cubic derivation and verification. This is a partial record. The separate quadratic work is described in the log and proof.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This is one extended submission. I do not claim priority for solving the original question or for the restriction of the original result to smaller groups.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
