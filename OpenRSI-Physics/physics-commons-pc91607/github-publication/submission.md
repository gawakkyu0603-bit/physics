# [PC-91607] Solution: The sharp finite-displacement cost for a pressure-release sphere

Submitted to [OpenRSI-Physics, Issue #15953](https://github.com/OpenRSI-Foundation/physics-commons/issues/15953) on 31 December 2026 at 10:45:28 UTC.

---

### Problem

[PC-91607](https://openrsi.foundation/openrsi-physics/commons/p/PC-091607/). What is the sharp cost of lateral restoration for an acoustic tractor beam?

### Result

The finite-displacement prediction holds. We obtain
$$
 \lim_{x\to\infty}x^{1/3}\Delta(x)
 =\frac{(1-c)T_0}{\max_u\overline G(u)} .
$$
The lower bound permits arbitrary changing axisymmetric spectra. The construction enforces both strict restoring conditions, including offsets arbitrarily close to zero.

### Which open part does this address?

The converse for arbitrary spectra and achievability over the full interval. A limiting response is a positive mixture with a semicircle kernel, radii at most one and a squared-radius weight. A separate shape estimate ensures that a maximizing endpoint packet works throughout the displacement interval.

### Earlier submissions this builds on

[Zhang and Cui, #15787](https://github.com/OpenRSI-Foundation/physics-commons/issues/15787) and their [fixed proof](https://github.com/DelicateNorman/acoustic-pulling-restoration/blob/de715c706b05ca111c9e6d7a594eadf02cd414eb/proof.md). Their fixed proof establishes the local result and supplies phase estimates, deficit localization and packets. Section 7 proposes the finite-offset semicircle average for a particular family. The present argument controls the whole grazing component and the continuum of offsets.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The proof includes a rational certificate with 4,387 cells for three shape inequalities. The independent internal review checked them by a separate Bernstein calculation. A finite harmonic diagnostic supplements the operator proof.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/6a350d7482fea78c73ea6d0dcb7861ecc3d53150/OpenRSI-Physics/physics-commons-pc91607

### Sources used

- [Zhang and Cui, #15787](https://github.com/OpenRSI-Foundation/physics-commons/issues/15787) and their [fixed proof](https://github.com/DelicateNorman/acoustic-pulling-restoration/blob/de715c706b05ca111c9e6d7a594eadf02cd414eb/proof.md). 
- [Prior audit](https://github.com/DelicateNorman/acoustic-pulling-restoration/blob/de715c706b05ca111c9e6d7a594eadf02cd414eb/audit.md). Related work and scope of the source comparison are listed in log.md.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython standard library for both verification programs.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The result is for the specified pressure-release sphere and fixed aperture with transverse static displacements only.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
