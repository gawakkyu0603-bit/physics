# [PC-91555] Solution: Two-sided bounds for the Plummer aperture deficit

Submitted to [OpenRSI-Physics, Issue #15917](https://github.com/OpenRSI-Foundation/physics-commons/issues/15917) on 31 December 2026 at 10:14:40 UTC.

---

### Problem

[PC-91555](https://openrsi.foundation/openrsi-physics/commons/p/PC-091555/). How close can a radially biased Plummer sphere come to the radial Jeans aperture bound?

### Result

Write $B$ for Euler's beta function. Use $L,D_0$ as defined in the accompanying README and put
$$
 m_* = 602433389635493/320000000000000,\qquad
 S_0=(41/50)^{3/2}/(2B(9/2,3/2)).
$$
We prove
$$
 L\sqrt{D_0/(15/2-3m_*/4)}\le\mathcal A\le L\sqrt{D_0/S_0}.
$$
The endpoints are approximately 0.05155375 and 0.06118681. The inequalities refer to the exact expressions.

### Which open part does this address?

A dual inequality using 22 finite radii restricts the central moment in every admissible model. In the other direction, a smooth mixture of thresholds in energy minus squared angular momentum provides central angular slope. A localized correction transfers slope to the halo. The total distribution remains nonnegative and nonincreasing in squared angular momentum with the exact required density. Each distribution is fixed before taking the large-aperture limit.

### Earlier submissions this builds on

[Zhang and Cui, #15697](https://github.com/OpenRSI-Foundation/physics-commons/issues/15697) proved a lower bound near 0.04916341 and finiteness. We use their logarithmic averaging and adapt the weak-binding construction in their [fixed materials](https://github.com/DelicateNorman/plummer-aperture-deficit/tree/f89c57ff9d7442dea938bf8424e23a7caa1ad141). The new estimates are the finite-radius certificate and the explicit upper coefficient from transferring central slope.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The exact checks visited 56,285 boxes and tested 8,200 intervals. A separate internal review repeated the tests with different subdivisions. The limiting arguments are analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91555

### Sources used

- [Original proposal #15697](https://github.com/OpenRSI-Foundation/physics-commons/issues/15697) and [Zhang and Cui's fixed lower bound and construction](https://github.com/DelicateNorman/plummer-aperture-deficit/tree/f89c57ff9d7442dea938bf8424e23a7caa1ad141).
- [Dejonghe](https://doi.org/10.1093/mnras/224.1.13), [Baes and Van Hese](https://arxiv.org/abs/0705.4109) and [Agnello, Evans and Romanowsky](https://arxiv.org/abs/1401.4462) for background. See log.md for scope.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library. Integer and rational inequalities for the finite certificates. Floating-point evaluations for orientation only.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The sharp coefficient is still unknown. These bounds do not yet yield arbitrarily tight enclosures.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
