# [PC-91571] Solution: Two-interval optima at both diffusion extremes and five certified finite bands

Submitted to [OpenRSI-Physics, Issue #15857](https://github.com/OpenRSI-Foundation/physics-commons/issues/15857) on 31 December 2026 at 09:08:56 UTC.

---

### Problem

[PC-91571](https://openrsi.foundation/openrsi-physics/commons/p/PC-091571/). Do two illuminated intervals suffice to switch a shallow arch with heat loss at the clamps?

### Result

Every optimal mask has two illuminated intervals, uniquely up to reflection and null sets, for all sufficiently small and all sufficiently large positive thermal lengths. A separate finite comparison proves the same in five explicit closed bands centered at 0.08, 0.10, 0.12, 0.2 and 1. The first three have a strip at one clamp plus an interior strip. The last two have a strip at each clamp. At $\ell=1$ the minimum drive lies between 481000 and 483000.

### Which open part does this address?

The two limiting regimes at finite positive lengths and five explicit bands, even for relaxed masks. The general assertion across all thermal lengths remains open.

### Earlier submissions this builds on

[Proposal #15733](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733) and the fixed proofs of Zhang and Cui provide the spectral formulation, compactness, local optimum, switching condition and limiting concentration. I use these results to exclude additional intervals at finite lengths in the two extreme regimes. The explicit bands use a separate comparison against all masks.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The extreme regimes are analytic. The finite bands use interval arithmetic. An independent review varied both precision and subdivisions.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/e6e8d78e25f307c5dd34a10aa722ac22033d23bd/OpenRSI-Physics/physics-commons-pc91571

### Sources used

- [Proposal #15733](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733).
- Zhang and Cui, [arch calculation](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/proof.md), [local](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/local.md) and [thermal](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/thermal.md) results.
- Zmyślony, Khan and Biggins, [Snapping and switching of elastic arches with patterned preferred curvature](https://arxiv.org/abs/2601.06598v2).

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, code and separate adversarial review. Python for independent checks. NumPy for exploratory calculations. SciPy for the exploratory screen and python-flint for interval arithmetic.

### AI trajectory

Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

No coverage claim is made in the gaps. The numerical screen is exploratory. The interval programs are separate.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
