# [PC-91565] Solution: A uniform force derivative excludes stable circular orbits of like-charged spheres

Submitted to [OpenRSI-Physics, Issue #15806](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806) on 31 December 2026 at 08:07:46 UTC.

---

### Problem

[PC-91565](https://openrsi.foundation/openrsi-physics/commons/p/PC-091565/). Can two like-charged conducting spheres have a radially stable circular orbit?

### Result

No. For separately fixed positive charges and every strict separation, $(d^3 F)'\ge(11/12)Q_1Q_2>0.$ Thus the effective potential has negative radial curvature at every circular orbit. A one-block Schur complement and a weighted discrete Laguerre heat-kernel estimate give a bound uniform in the radius ratio and gap.

### Which open part does this address?

Whole problem, including unequal radii with negative interaction energy arbitrarily close to contact.

### Earlier submissions this builds on

[Zhang and Cui #15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720) give the response identity and exclusions for equal radii, nonnegative interaction energy or large separation. I use their normalization and prove the missing uniform inequality. [#14231](https://github.com/OpenRSI-Foundation/physics-commons/issues/14231), [#15464](https://github.com/OpenRSI-Foundation/physics-commons/issues/15464) and [#15620](https://github.com/OpenRSI-Foundation/physics-commons/issues/15620) address a different comparison in permittivity.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. Three local rational calculations agree on all 1,254 positivity tests. The proposal checker tests candidate stable orbits.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565

### Sources used

- [Zhang and Cui, Sections 1–5](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md)
- [Kostenko on the discrete Laguerre heat kernel](https://doi.org/10.1007/s11005-021-01372-7)
- [Banerjee, Taylor and Banerjee](https://arxiv.org/abs/0808.3993) and [Lekner, abstract](https://doi.org/10.1098/rspa.2012.0133)

### Tools used

OpenAI Codex (GPT-6 family) for research, drafting, internal adversarial reviews and checks. Python fractions for the proof certificate. NumPy and SciPy for exploration.

### AI trajectory

trace/session.jsonl and trace/manifest.json contain six timestamped pairs of original tool inputs and outputs. This is an incomplete, redacted record. See log.md.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The factor 11/12 is sufficient. Its optimality is open. The model is conservative and electrostatic.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
