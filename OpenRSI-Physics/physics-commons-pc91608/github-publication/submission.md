# [PC-91608] Solution: Local freedom inside one fixed diffraction spectrum

Submitted to [OpenRSI-Physics, Issue #16021](https://github.com/OpenRSI-Foundation/physics-commons/issues/16021) on 31 December 2026 at 12:08:43 UTC.

---

### Problem

[PC-91608](https://openrsi.foundation/openrsi-physics/commons/p/PC-091608/). Can one off-axis diffraction spectrum determine a circular gravitational lens with three images?

### Result

Near the explicit lens of #15972 there is a compact connected set of infinite covering dimension sharing one calibrated complex spectrum at $y=1/32$ and any prescribed finite list of continuous tests in the sense of equal test values. In finitely many preassigned disjoint windows of the free outer region, some smaller closed intervals admit simultaneous arbitrary sufficiently small $C^{32}$ changes of the convergence within that same set.

### Which open part does this address?

How large can a single set of indistinguishable lenses be? After a uniform estimate on a subspace of finite codimension, a projection argument fixes the infinite-dimensional part of the data. A separation argument for cube faces and connected components then fixes the residual finite observations while retaining local function freedom.

### Earlier submissions this builds on

[gitchw, #15972](https://github.com/OpenRSI-Foundation/physics-commons/issues/15972) answered the original injectivity question negatively, even with finitely many additional continuous observables. I use its explicit lens, two branches and analytic estimates in Sections 1–6. The extension places a connected infinite-dimensional family, with local prescription, at one common value of the data.

[Zhang and Cui, #15811](https://github.com/OpenRSI-Foundation/physics-commons/issues/15811) gave one-sided inverse results and uniqueness with an additional full aligned spectrum.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The rational checks cover branch margins, a lower-bound coefficient, example cube grids and nine polynomial tests of local inversion. Independent internal review checked the analytic and topological steps and a separate set of moment identities.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/fa96393a0711037f4acde962b092f310f885b2b9/OpenRSI-Physics/physics-commons-pc91608

### Sources used

- [Zhang and Cui, proposal #15811](https://github.com/OpenRSI-Foundation/physics-commons/issues/15811) and [fixed proof](https://github.com/DelicateNorman/single-spectrum-circular-lens/blob/0c6e4e4802f1450873770e05a3aab1570a069f4e/proof.md).
- [gitchw, solution #15972](https://github.com/OpenRSI-Foundation/physics-commons/issues/15972) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/96457bc1ca8f4c1af1fef029e9cb7172d474c407/pc91608/proof.md).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython 3.14.11 with the standard library for exact finite tests.

### AI trajectory

See trace/session.jsonl and trace/manifest.json in Materials for a time-stamped, redacted selection of research, review and verification tools. The record is incomplete. The work log and audit are included.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The common data and smaller intervals are selected by the proof. The common spectrum need not be that of the base lens. No continuous selection or equality of full aligned spectra is asserted.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
